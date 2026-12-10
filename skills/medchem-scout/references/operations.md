# Scout Agent operations

Use an absolute package path and the interpreter with installed Scout dependencies. PACKAGE refers to the extracted MedChem-Scout folder. From its root:

```text
python agent_tools/package.py verify
python agent_tools/scout_agent.py doctor
python agent_tools/scout_agent.py --root /work/scout-runs scan --input /work/papers
python agent_tools/scout_agent.py --root /work/scout-runs start --config /work/task.json
python agent_tools/scout_agent.py --root /work/scout-runs list
python agent_tools/scout_agent.py --root /work/scout-runs status --id TASK_ID
python agent_tools/scout_agent.py --root /work/scout-runs wait --id TASK_ID --timeout 30
python agent_tools/scout_agent.py --root /work/scout-runs pause --id TASK_ID
python agent_tools/scout_agent.py --root /work/scout-runs resume --id TASK_ID
python agent_tools/scout_agent.py --root /work/scout-runs trace --id TASK_ID
python agent_tools/scout_agent.py --root /work/scout-runs trace --id TASK_ID --name worker.log --offset 0
python agent_tools/scout_agent.py --root /work/scout-runs export --id TASK_ID --output /work/export-new
```

Global --root precedes the subcommand. Installed Skill scripts/run.py accepts the same arguments and uses package-location.json; keep that package at its recorded path or reinstall into a fresh project. Current-working-directory paths apply to --root/--output/--input. Paths inside task JSON resolve relative to that JSON. Read returned JSON, never guess a task ID or export path. trace without name lists files; named reads return next_offset for bounded chunks and redact stored run credentials.

Task examples are in examples/agent/classic.json and custom.json. Copy to your work directory and set input, workflow, template, parser(local/mineru/cached), parse_manifest when cached, api.base_url/model/mode/timeout/bypass_proxy, java_path/opsin_jar, pubchem, workers(1-16), llm_workers(1-64), table_boost and custom profile. A profile contains name and fields{name,instruction,type,scope,sources,enabled}; keep structure/ID fields reserved. Preserve assay/target/units/time and positive/negative evidence; one dose is not automatically Dmax or DC50. scan returns groups for optional explicit file-role correction before start.

Credentials: SCOUT_API_KEY (or DASHSCOPE_API_KEY) and MINERU_API_KEY. Alternatively pass --secrets-file PRIVATE.json to doctor/start/resume; only api_key/mineru_api_key string keys are accepted. Put the file outside the package or under an ignored .private directory, restrict local access and never echo it. No secret values are CLI arguments. Stored keys remain under the run root .private; resume can use saved keys or updated credentials. Java/OPSIN and model credentials must be ready for real extraction. doctor is local only; live_local_checks_passed is not remote authentication or extraction accuracy.

Offline engineering checks:

```text
python agent_tools/scout_agent.py --root /work/offline demo --workflow classic
python agent_tools/scout_agent.py --root /work/offline demo --workflow custom
python agent_tools/selftest.py --output /work/scout-selftest
```

Run one task at a time per root; wait for the previous task to stop before the next start. Use one coordinator for lifecycle mutations. A browser can inspect the same root, but do not simultaneously start/pause/resume through another controller. Closing the browser does not stop workers. Pause waits for in-flight calls/timeout; await paused/running=false before maintenance. Unexpected exits become interrupted; inspect error/trace and resume only with the original frozen code/inputs/settings. Credentials can change; scientific configuration cannot be rewritten in place.

Exit2 indicates error, missing dependencies or failed/interrupted/needs_attention status. Exit0 from wait can still mean running=true when the bounded wait expires. Recheck until a terminal state; do not equate exit0 with completion. Export normally requires completed and a new destination. --allow-partial is an explicit exception and writes a partial receipt; downstream quality checks still apply. Preserve original and exported knowledge JSON plus structure_sources.csv and manifests. Skills curation occurs downstream, not inside Scout.

User pages: /extract, /workbench; developer traces: /developer, on the loopback server started with `python -m medchem_scout.scout.server --root /work/scout-runs --port 8870`. Both user pages retain API/MinerU fields, article/global concurrency, table enhancement, progress, pause/resume and downloads. See docs/USER_GUIDE.md and docs/DEVELOPER_GUIDE.md in the package.
