"""Local-only Scout web app: two extraction pages and full developer traces."""
from pathlib import Path
from http.server import ThreadingHTTPServer,BaseHTTPRequestHandler
from urllib.parse import urlparse,parse_qs
import argparse,importlib.util,json,secrets,subprocess,sys
from medchem_scout.scout.manager import Manager,profile
from medchem_scout.core.checkpoints import read_json

def make_server(root,port=8870):
    manager=Manager(root);token=secrets.token_urlsafe(32);static=Path(__file__).with_name('static')
    class Handler(BaseHTTPRequestHandler):
        def log_message(self,*args):pass
        def send(self,data,code=200,mime='application/json; charset=utf-8',filename=None):
            raw=data if isinstance(data,bytes) else json.dumps(data,ensure_ascii=False).encode('utf-8')
            self.send_response(code);self.send_header('Content-Type',mime);self.send_header('Content-Length',str(len(raw)))
            self.send_header('Cache-Control','no-store');self.send_header('X-Content-Type-Options','nosniff')
            self.send_header('Content-Security-Policy',"default-src 'self'; script-src 'self'; style-src 'self'; connect-src 'self'; frame-ancestors 'none'")
            if filename:self.send_header('Content-Disposition','attachment; filename="'+filename+'"')
            self.end_headers();self.wfile.write(raw)
        def safe(self,mutation=False):
            allowed={f'127.0.0.1:{self.server.server_port}',f'localhost:{self.server.server_port}'}
            if self.headers.get('Host') not in allowed or self.headers.get('Origin') not in {None,*('http://'+h for h in allowed)}:
                self.send({'error':'Host or Origin rejected'},403);return False
            if mutation and self.headers.get('X-Scout-Token')!=token:
                self.send({'error':'Session token required; refresh the page'},403);return False
            return True
        def do_GET(self):
            if not self.safe():return
            url=urlparse(self.path);q={k:v[0] for k,v in parse_qs(url.query).items()}
            try:
                if url.path in {'/','/extract','/workbench','/developer'}:
                    return self.send((static/'index.html').read_bytes(),mime='text/html; charset=utf-8')
                if url.path in {'/app.js','/style.css'}:
                    return self.send((static/url.path[1:]).read_bytes(),mime='text/javascript; charset=utf-8' if url.path.endswith('.js') else 'text/css; charset=utf-8')
                if url.path=='/api/config':
                    return self.send({'token':token,'version':'0.1.0','root':str(manager.root),
                        'templates':{k:profile(k) for k in ('inhibitor','degrader','agonist','custom')},'defaults':read_json(manager.private/'local_defaults.json',{})})
                if url.path=='/api/runs':return self.send(manager.list())
                if url.path=='/api/status':return self.send(manager.status(q['id']))
                if url.path=='/api/traces':return self.send(manager.trace_files(q['id']))
                if url.path=='/api/trace':return self.send(manager.trace(q['id'],q['name'],int(q.get('offset',0))))
                if url.path in {'/api/results','/api/download'}:
                    root=manager.path(q['id']);manifest=read_json(root/'export_manifest.json',{})
                    name=q.get('name','knowledge.json')
                    if name not in manifest.get('files',{}):raise ValueError('This export is not ready')
                    path=(root/manifest['files'][name]).resolve()
                    if not path.is_relative_to(root):raise ValueError('Invalid export path')
                    if url.path=='/api/results':
                        data=read_json(path,{})
                        # Results endpoint only serves the structured knowledge table.
                        if name!='knowledge.json':raise ValueError('Use download for other artifacts')
                        return self.send(data)
                    return self.send(path.read_bytes(),mime='application/octet-stream',filename=Path(name).name)
                self.send({'error':'Not found'},404)
            except (ValueError,KeyError,OSError) as exc:self.send({'error':str(exc)},400)
        def do_POST(self):
            if not self.safe(True):return
            try:
                n=int(self.headers.get('Content-Length','0'))
                if not 0<n<=2_000_000:raise ValueError('Invalid request size')
                data=json.loads(self.rfile.read(n));action=urlparse(self.path).path
                if action=='/api/scan':return self.send(manager.scan(data['path']))
                if action=='/api/start':return self.send(manager.start(data))
                if action=='/api/pause':return self.send(manager.pause(data['id']))
                if action=='/api/resume':return self.send(manager.resume(data['id'],data.get('api')))
                if action=='/api/doctor':
                    import rdkit
                    java=data.get('java_path') or 'java';jar=Path(data.get('opsin_jar') or '__missing__')
                    try:
                        run=subprocess.run([java,'-version'],capture_output=True,timeout=8,creationflags=subprocess.CREATE_NO_WINDOW if sys.platform=='win32' else 0)
                        java_ready=run.returncode==0
                    except (OSError,subprocess.TimeoutExpired):java_ready=False
                    return self.send({'python':sys.version.split()[0],'rdkit':rdkit.__version__,'java_ready':java_ready,'opsin_jar_ready':jar.is_file(),
                        'decimer_installed':importlib.util.find_spec('DECIMER') is not None,'api_key_entered':bool(data.get('api',{}).get('api_key')),
                        'note':'Local dependency check only; API authentication and scientific extraction are not tested by this check.'})
                self.send({'error':'Unknown action'},404)
            except (ValueError,KeyError,OSError,RuntimeError) as exc:self.send({'error':str(exc)},400)
    server=ThreadingHTTPServer(('127.0.0.1',port),Handler);server.manager=manager
    return server

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',default='runs/scout');p.add_argument('--port',type=int,default=8870);a=p.parse_args(argv)
    server=make_server(a.root,a.port)
    print(f'MedChem Scout: http://127.0.0.1:{server.server_port}/extract | /workbench | /developer',flush=True)
    try:server.serve_forever()
    except KeyboardInterrupt:pass
    finally:server.server_close()

if __name__=='__main__':main()
