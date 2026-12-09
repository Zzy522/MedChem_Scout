"""Explicit proposals authored by the conversation Agent, one tuple -> one molecule.

No remote model call, Cartesian product, random sampling or reuse of A/B molecules.
C/D/E are exploratory information-use strategies in a shared, already informed context.
"""
from common import *
# Each whitespace-delimited entry is ONE complete proposed ordered decoration tuple.
# '~' separates sites. Shared chemical fragments do not expand into combinations.
PROPOSALS={
'nlrp3':{
1:{
'C':'''*C~*c1ccncc1 *CCC~*c1cccnc1 *C(C)C~*c1ccncc1 *C1CC1~*c1cccnc1 *CCO~*c1ccncc1 *CCOC~*c1cccnc1 *CCF~*c1ccccn1 *CC(F)F~*c1ccncc1 *COC~*c1cccnc1 *C1COC1~*c1ccncc1 *C1CCOCC1~*c1cccnc1 *CC~*c1ncccn1 *CC~*c1cnccn1 *CC~*c1ccccc1 *CC~*c1ccoc1 *CC~*c1ccsc1 *C~*c1ccccn1 *C~*c1cnccn1 *CCC~*c1cc(F)cnc1 *CCO~*c1cc(F)cnc1 *CCF~*c1cc(C)cnc1 *C(C)C~*c1cc(OC)cnc1 *C1CC1~*c1cc(F)ccn1 *CCOC~*c1ccncc1 *C~*c1cc(OC)cnc1 *CC~*c1cc(C#N)cnc1''',
'D':'''*C~*c1cccnc1 *CC~*c1ccncc1 *CC~*c1ccccn1 *CC~*c1cc(F)cnc1 *CC~*c1cc(C)cnc1 *CC~*c1cc(OC)cnc1 *CC~*c1cc(Cl)cnc1 *CC~*c1cnccn1 *CC~*c1ncccn1 *CC~*c1nccnc1 *CC~*c1cc(C#N)cnc1 *CC~*c1cc(C(F)F)cnc1 *CC~*c1cc(CO)cnc1 *CC~*c1cc(COC)cnc1 *CCF~*c1cccnc1 *CC(F)F~*c1cccnc1 *CCC~*c1ccncc1 *C1CC1~*c1ccncc1 *CCO~*c1cccnc1 *C~*c1ccncc1 *C~*c1cc(F)cnc1 *CCF~*c1cc(F)cnc1 *CCF~*c1ccncc1 *CC~*c1ccc(F)nc1 *CC~*c1c(F)cccn1 *CC~*c1cc(N)cnc1''',
'E':'''*CC~*c1ccncc1 *CC~*c1ccccn1 *CC~*c1ncccn1 *CC~*c1cnccn1 *CC~*c1nccnc1 *CC~*c1cc(F)cnc1 *CC~*c1ccc(F)nc1 *CC~*c1c(F)cccn1 *CC~*c1cc(C)cnc1 *CC~*c1ccc(C)nc1 *CC~*c1cc(OC)cnc1 *CC~*c1cc(CO)cnc1 *CC~*c1cc(C#N)cnc1 *CC~*c1cc(C(F)F)cnc1 *CC~*c1cc(COC)cnc1 *CC~*c1cc(N)cnc1 *CC~*c1cc(NC)cnc1 *CC~*c1cc(Cl)cnc1 *CC~*c1ncc(F)cn1 *CC~*c1ncc(C)cn1 *CC~*c1cnc(F)cn1 *CC~*c1cc(F)c(F)nc1 *C~*c1cccnc1 *CCF~*c1cccnc1 *CC(F)F~*c1cccnc1 *C~*c1ccncc1'''},
2:{
'C':'''*C~*C *C~*CC *C~*CCO *CC~*C *CC~*CC *CC~*CCC *CC~*C(C)C *CC~*CCF *CCC~*C *C(C)C~*C *C1CC1~*C *C1CCC1~*C *COC~*C *CCO~*C *CCF~*C *C(F)F~*C *C~*C1CC1 *CC~*C1COC1 *CC~*CCOC *C~*COC *C~*CCOC *CCC~*CCO *C1CC1~*CC *C~*CCN(C)C *CC~*CCN(C)C *C~*CC(F)F''',
'D':'''*CC~*C *CC~*CC *CC~*CCO *CC~*CCF *CC~*CC(F)F *CC~*COC *CC~*C(C)C *CC~*C1CC1 *CC~*C1COC1 *CC~*C1CCOCC1 *CC~*CCC *CC~*CCCO *CC~*CCOCC *CC~*CCN(C)C *C~*CCOC *C~*CC *C~*CCO *C~*C *C1CC1~*CCOC *CCF~*CCOC *C(F)F~*CCOC *CCC~*CCOC *COC~*CCOC *CCO~*CCOC *CC~*CCOC(F)F *CC~*CCOC(F)(F)F''',
'E':'''*CC~*C *CC~*CC *CC~*CCF *CC~*CC(F)F *CC~*CCO *CC~*COC *CC~*C(C)C *CC~*C1CC1 *CC~*C1CCC1 *CC~*C1COC1 *CC~*C1CCOCC1 *CC~*CCCO *CC~*CCOC(F)F *CC~*CCOC(F)(F)F *CC~*CCOCC *CC~*CC(C)O *CC~*CC(C)OC *CC~*CC1COC1 *CC~*CC(=O)N *CC~*CCOC(C)C *C~*CCOC *C~*CCO *CCF~*CCOC *C(F)F~*CCOC *C1CC1~*CCOC *CCC~*CCOC'''},
3:{
'C':'''*CC~*N1CCOCC1 *C(C)C~*N1CCOCC1 *C1CC1~*N1CCOCC1 *CCF~*N1CCOCC1 *CCO~*N1CCOCC1 *C~*N1CCCC1 *C~*N1CCCCC1 *C~*N1CCC1 *C~*N1CCN(C)CC1 *C~*NCCC *C~*NCCO *C~*NCCOC *C~*N(C)C *C~*NCC(F)F *C~*NC1CC1 *C~*NC1COC1 *C~*N1CCOC1 *C~*N1CCSCC1 *CC~*NCCC *CC~*NCCO *CC~*N1CCCC1 *CC~*N1CCC1 *C1COC1~*N1CCOCC1 *C~*NCc1ccncc1 *C~*NC(C)C *C~*N1CCC(O)CC1''',
'D':'''*C~*NCCC *C~*NCC *C~*NCCCC *C~*NC(C)C *C~*NC1CC1 *C~*NCCO *C~*NCCOC *C~*NCCF *C~*NCC(F)F *C~*N1CCCC1 *C~*N1CCCCC1 *C~*N1CCC1 *C~*N1CCOC1 *C~*N1CCN(C)CC1 *C~*N1CCC(O)CC1 *C~*N1CC(O)CC1 *C~*NCC1CC1 *C~*NCCC(F)F *CC~*N1CCOCC1 *CCF~*N1CCOCC1 *CC~*NCCC *CC~*NCCO *C(C)C~*N1CCOCC1 *C~*N(C)CCO *C~*N(C)CCC *C~*NC1COC1''',
'E':'''*C~*N1CCOC1 *C~*N1CCC1 *C~*N1CCCC1 *C~*N1CCCCC1 *C~*N1CCN(C)CC1 *C~*N1CCC(O)CC1 *C~*N1CC(O)CC1 *C~*N1CC(C)OCC1 *C~*N1CC(F)CCC1 *C~*N1CCOC(C)C1 *C~*N1CCSCC1 *C~*NCCO *C~*NCCOC *C~*NCCC *C~*NCC *C~*NCCF *C~*NCC(F)F *C~*NCC1CC1 *C~*NC1COC1 *C~*N(C)CCO *C~*N(C)CCC *C~*NC(C)CO *CC~*N1CCOCC1 *CCF~*N1CCOCC1 *C1CC1~*N1CCOCC1 *C~*N1CCC(CO)CC1'''},
4:{
'C':'''*F~*C(F)(F)F *Cl~*C(F)F *Cl~*C *Cl~*OC *Cl~*C#N *Cl~*N(C)C *C~*C(F)(F)F *OC~*C(F)(F)F *C#N~*C(F)(F)F *O~*C(F)(F)F *F~*CCO *F~*COC *C1CC1~*C#N *CC~*F *N~*Cl *OC~*F *C(=O)N~*F *C(=O)N(C)C~*C *C1COC1~*F *N1CCOCC1~*F *Cl~*C1CC1 *Cl~*C1COC1 *C#N~*OC *F~*S(=O)(=O)C *CCO~*F *Cl~*CCO''',
'D':'''*F~*C(F)(F)F *Br~*C(F)(F)F *C~*C(F)(F)F *OC~*C(F)(F)F *C#N~*C(F)(F)F *O~*C(F)(F)F *C(F)F~*C(F)(F)F *CO~*C(F)(F)F *CCO~*C(F)(F)F *C(=O)N~*C(F)(F)F *Cl~*C(F)F *Cl~*CF *Cl~*C#N *Cl~*OC *Cl~*CCO *Cl~*COC *F~*C(F)F *F~*C#N *F~*OC *C~*C#N *OC~*C#N *C1CC1~*C(F)(F)F *Cl~*C1CC1 *Cl~*C1COC1 *Cl~*S(=O)(=O)C *Cl~*C(=O)N''',
'E':'''*F~*C(F)(F)F *C~*C(F)(F)F *OC~*C(F)(F)F *O~*C(F)(F)F *C#N~*C(F)(F)F *CO~*C(F)(F)F *CCO~*C(F)(F)F *C(=O)N~*C(F)(F)F *C(=O)N(C)C~*C(F)(F)F *C(F)F~*C(F)(F)F *N~*C(F)(F)F *N(C)C~*C(F)(F)F *C1CC1~*C(F)(F)F *C1COC1~*C(F)(F)F *S(=O)(=O)C~*C(F)(F)F *Cl~*C(F)F *Cl~*CF *Cl~*C#N *Cl~*OC *Cl~*CCO *Cl~*COC *F~*C(F)F *F~*C#N *OC~*C#N *C~*C(F)F *Cl~*C(=O)N'''},
5:{
'C':'''*CC~*C(F)(F)F *CCC~*C(F)(F)F *C(C)C~*C(F)(F)F *C1CC1~*C(F)(F)F *CCO~*C(F)(F)F *CCOC~*C(F)(F)F *CCF~*C(F)(F)F *CC(F)F~*C(F)(F)F *C1COC1~*C(F)(F)F *C~*F *C~*Cl *C~*C#N *C~*OC *C~*C(F)F *C~*C *C~*C1CC1 *CC~*F *CCO~*F *CCF~*Cl *CC~*C#N *CC~*OC *CCO~*C(F)F *CCOC~*Cl *C~*C(=O)N *C~*S(=O)(=O)C *C1COC1~*Cl''',
'D':'''*CC~*C(F)(F)F *CCF~*C(F)(F)F *CC(F)F~*C(F)(F)F *CCO~*C(F)(F)F *CCOC~*C(F)(F)F *C1CC1~*C(F)(F)F *C1COC1~*C(F)(F)F *C(C)C~*C(F)(F)F *C~*C(F)F *C~*CF *C~*F *C~*Cl *C~*C#N *C~*OC *C~*CO *CC~*C(F)F *CCF~*C(F)F *CCO~*C(F)F *CC~*Cl *CC~*F *CCO~*Cl *CCOC~*F *C~*C(=O)N *C~*S(=O)(=O)C *C~*C1CC1 *C~*C1COC1''',
'E':'''*CC~*C(F)(F)F *CCF~*C(F)(F)F *CC(F)F~*C(F)(F)F *CCO~*C(F)(F)F *CCOC~*C(F)(F)F *C1CC1~*C(F)(F)F *C1COC1~*C(F)(F)F *C(C)C~*C(F)(F)F *CCCO~*C(F)(F)F *CC(C)O~*C(F)(F)F *CC1COC1~*C(F)(F)F *CCC~*C(F)(F)F *C~*C(F)F *C~*CF *C~*F *C~*Cl *C~*C#N *C~*CO *C~*OC *CC~*C(F)F *CCF~*C(F)F *CCO~*C(F)F *CC~*Cl *CCO~*Cl *C~*C(=O)N *C1COC1~*C(F)F'''}},
'gspt1':{
1:{
'C':'''*CC~*c1ccccc1 *C(C)C~*c1ccccc1 *CCF~*c1ccccc1 *C1CC1~*c1ccccc1 *CCO~*c1ccccc1 *C~*c1ccncc1 *C~*c1cccnc1 *C~*c1ccccn1 *C~*c1ccoc1 *C~*c1ccsc1 *C~*C1CC1 *C~*C1CCCCC1 *C~*C1COC1 *C~*c1ccc(F)cc1 *C~*c1cccc(F)c1 *C~*c1ccc(OC)cc1 *C~*c1ccc(C#N)cc1 *C~*c1ccc(C)cc1 *CC~*c1ccncc1 *CC~*c1cccnc1 *CCF~*c1ccncc1 *C1COC1~*c1ccccc1 *CC~*c1ccoc1 *C~*c1ccc(CO)cc1 *C~*c1ccc(N)cc1 *C~*c1ncccn1''',
'D':'''*CC~*c1ccccc1 *CCF~*c1ccccc1 *C1CC1~*c1ccccc1 *CCO~*c1ccccc1 *C~*c1ccc(F)cc1 *C~*c1cccc(F)c1 *C~*c1ccccc1F *C~*c1ccncc1 *C~*c1cccnc1 *C~*c1ccccn1 *C~*c1ccc(C)cc1 *C~*c1cccc(C)c1 *C~*c1ccc(OC)cc1 *C~*c1ccc(CO)cc1 *C~*c1ccc(C#N)cc1 *C~*c1ncccn1 *C~*c1cnccn1 *C~*c1ccoc1 *C~*c1ccsc1 *C~*c1cc(F)cnc1 *CC~*c1ccc(F)cc1 *CCF~*c1ccc(F)cc1 *CC~*c1ccncc1 *C~*c1ccc(C(F)F)cc1 *C(C)C~*c1ccccc1 *C~*c1ccc(CCO)cc1''',
'E':'''*C~*c1ccc(F)cc1 *C~*c1cccc(F)c1 *C~*c1ccccc1F *C~*c1ccncc1 *C~*c1cccnc1 *C~*c1ccccn1 *C~*c1ccc(C#N)cc1 *C~*c1ccc(CO)cc1 *C~*c1ccc(OC)cc1 *C~*c1ccc(C)cc1 *C~*c1cccc(C)c1 *C~*c1ncccn1 *C~*c1cnccn1 *C~*c1cc(F)cnc1 *C~*c1ccc(C(F)F)cc1 *C~*c1cc(F)cc(F)c1 *C~*c1ccc(CCO)cc1 *CC~*c1ccccc1 *CCF~*c1ccccc1 *C1CC1~*c1ccccc1 *C(C)C~*c1ccccc1 *CCO~*c1ccccc1 *CC~*c1ccc(F)cc1 *CCF~*c1ccncc1 *CC~*c1cccnc1 *C~*c1cc(C#N)cnc1'''},
2:{
'C':'''*C *CC *CCC *C(C)C *C(C)(C)C *C1CC1 *C1CCC1 *C1CCCC1 *C1CCCCC1 *C1COC1 *C1CCOCC1 *CCO *CCOC *CCF *CC(F)F *C(F)F *CF *COC *CCN(C)C *CC(C)O *CCCO *CCOC(F)F *C(F)(F)C *CC(F)(F)F *Cc1ccncc1 *c1ccncc1''',
'D':'''*C(F)F *CF *CC(F)(F)F *C(F)(F)C *C(F)(F)CC *C(F)C *C(F)CF *CC(F)F *CCF *C(C)F *C(C)(C)F *C(C)(C)C *C(C)C *C1CC1 *C1CCC1 *C1COC1 *C1CCOCC1 *CCOC *CCO *CCOC(F)F *CCOC(F)(F)F *CC1CC1 *C1CC1F *C1CC(F)C1 *CCCO *C(C)CO''',
'E':'''*C(F)F *CF *C(F)(F)C *C(F)(F)CC *CC(F)(F)F *C(F)(F)CO *C(F)(F)COC *C(F)(F)C1CC1 *CC(F)F *C(F)CF *C(F)C *C(C)F *C(C)(C)F *C1CC1 *C1CC1F *C1CC(F)C1 *C1COC1 *CCOC(F)(F)F *CCOC(F)F *C(C)OC *CC(F)CO *C(F)(F)C(F)F *CC1COC1 *C1CCC1 *C(C)CO *CCOC'''},
3:{
'C':'''*CC~*C(C)(C)C *C1CC1~*C(C)(C)C *CCO~*C(C)(C)C *CCF~*C(C)(C)C *C~*C *C~*CC *C~*C(C)C *C~*C1CC1 *C~*C1CCC1 *C~*C1CCCC1 *C~*C1COC1 *C~*C1CCOCC1 *C~*C(F)(F)F *C~*C(F)F *C~*OC *C~*C#N *C~*CCO *C~*COC *C~*C(C)(C)F *C~*C(C)(C)O *CC~*C1CC1 *CC~*C1COC1 *C1CC1~*C1CCC1 *C~*S(=O)(=O)C *C~*N1CCOCC1 *C~*C(=O)N''',
'D':'''*C~*C(C)C *C~*C1CC1 *C~*C1CCC1 *C~*C1CCCC1 *C~*C1CCCCC1 *C~*C1COC1 *C~*C1CCOCC1 *C~*C(F)(F)F *C~*C(F)F *C~*C(C)(C)F *C~*CC(F)(F)F *C~*CCO *C~*COC *C~*C(C)(C)O *C~*CC(C)C *C~*C1CC1F *C~*CC1CC1 *C~*C1CCC(F)C1 *CC~*C(C)(C)C *CCF~*C(C)(C)C *C1CC1~*C(C)(C)C *C~*OC *C~*C#N *C~*C(=O)N *C~*C1CC(F)C1 *C~*CC(C)O''',
'E':'''*C~*C(C)(C)F *C~*C1CC1 *C~*C1CCC1 *C~*C1CCCC1 *C~*C1CCCCC1 *C~*C1COC1 *C~*C1CCOCC1 *C~*C(F)(F)F *C~*C(F)F *C~*CC(F)(F)F *C~*C(C)(C)O *C~*CC(C)C *C~*CC1CC1 *C~*C1CC1F *C~*C1CC(F)C1 *C~*C1CCC(F)C1 *C~*C1CCC(O)C1 *C~*C1CC(C)C1 *C~*C(C)C *C~*C(C)CO *C~*CC(C)O *C~*C(C)(C)CO *C~*C1CCOC1 *C~*S(=O)(=O)C *CC~*C(C)(C)C *CCF~*C(C)(C)C'''},
4:{
'C':'''*C~*C *CC~*C *CCC~*C *C(C)C~*C *C1CC1~*C *C1CCC1~*C *C1COC1~*C *CCO~*C *CCF~*C *CC(F)F~*C *CCN(C)C~*C *CCOC~*F *CCOC~*Cl *CCOC~*CC *CCOC~*C#N *CCO~*F *CCF~*F *C1COC1~*F *CCOC~*OC *CCOC~*CO *CCOC~*C(F)F *CCOC~*C(F)(F)F *CCCO~*C *COC~*C *CC1CC1~*C *CCOC(F)F~*C''',
'D':'''*CCO~*C *CCF~*C *CC(F)F~*C *C1COC1~*C *C1CCOCC1~*C *CCOC(F)F~*C *CCOC(F)(F)F~*C *CCOCC~*C *CCCO~*C *C(C)CO~*C *CC(C)OC~*C *CC(C)O~*C *CCOC(C)C~*C *C1CCC(O)CC1~*C *CCOC~*F *CCOC~*Cl *CCOC~*CC *CCOC~*C#N *CCOC~*CO *CCOC~*C(F)F *CCO~*F *C1COC1~*F *CCF~*F *CC1COC1~*C *CCN1CCOCC1~*C *CCOC~*OC''',
'E':'''*CCO~*C *CCCO~*C *CCOCC~*C *CCOC(F)F~*C *CCOC(F)(F)F~*C *CC(C)OC~*C *CC(C)O~*C *C(C)CO~*C *C1COC1~*C *C1CCOCC1~*C *C1CCC(O)CC1~*C *CC1COC1~*C *CC1CCOCC1~*C *CCOC(C)C~*C *CCOC~*F *CCOC~*CC *CCOC~*C(F)F *CCOC~*CO *CCOC~*C#N *CCO~*F *CCO~*C(F)F *C1COC1~*F *CCF~*C *CC(F)F~*C *CCN1CCOCC1~*C *CCOC~*OC'''},
5:{
'C':'''*CC~*Cl *C1CC1~*Cl *C(F)F~*Cl *C(F)(F)F~*Cl *CO~*Cl *OC~*Cl *CCO~*Cl *C~*F *C~*Br *C~*C#N *C~*OC *C~*C *C~*C(F)F *C~*C(F)(F)F *F~*Cl *C#N~*Cl *C1COC1~*Cl *C(=O)N~*Cl *N(C)C~*Cl *CC~*F *CC~*OC *C1CC1~*F *CO~*F *OC~*F *CCO~*F *C~*C1CC1''',
'D':'''*CC~*Cl *C1CC1~*Cl *C(F)F~*Cl *CF~*Cl *C(F)(F)F~*Cl *CO~*Cl *OC~*Cl *C#N~*Cl *CCO~*Cl *C~*F *C~*Br *C~*C(F)F *C~*C(F)(F)F *C~*C#N *C~*OC *F~*Cl *C1COC1~*Cl *C(=O)N~*Cl *CC~*F *C1CC1~*F *C(F)F~*F *CO~*F *C~*CC *C~*C1CC1 *CC~*C#N *OC~*F''',
'E':'''*CF~*Cl *C(F)F~*Cl *C(F)(F)F~*Cl *CC~*Cl *C1CC1~*Cl *C1CCC1~*Cl *C1COC1~*Cl *CO~*Cl *CCO~*Cl *OC~*Cl *C#N~*Cl *C(=O)N~*Cl *C(C)F~*Cl *CCF~*Cl *CC(F)F~*Cl *C(C)O~*Cl *C~*F *C~*Br *C~*C(F)F *C~*C#N *C~*OC *CF~*F *C(F)F~*F *CC~*F *C1CC1~*F *CO~*F'''}}
}

STRATEGIES={
'C':'通用性质与片段覆盖设计；未在设计清单中引用项目测定实例或显式SAR。当前Agent已接触项目知识，不能宣称信息隔离。',
'D':'参考类似物定量实例作局部探索；缺失条件及跨骨架数据只作弱参考，不推导统一效力排序；未显式使用SAR规则。',
'E':'显式保留或小步检验SAR涉及的关键局部结构，标记违背SAR或仅有建模支持的探索；不承诺改善活性。'}
def main():
    manifest=[]
    for target in ['nlrp3','gspt1']:
        for method in ['C','D','E']:
            rows=[];seen=set();stats=[]
            for task in [t for t in tasks() if t['target']==target]:
                entries=PROPOSALS[target][task['ordinal']][method].split();counts=Counter();accepted=0;trace=[]
                for n,entry in enumerate(entries,1):
                    dec=entry.split('~');assembled=assemble(task['template'],dec)
                    s,reason=validate(assembled,task) if assembled else (None,'invalid_fragment_or_assembly')
                    if s and s in seen:reason='duplicate'
                    counts[reason]+=1
                    trace.append({'proposal':n,'decorations':dec,'assembled_smiles':assembled,'validated_smiles':s,'status':reason})
                    if reason=='valid':
                        seen.add(s);accepted+=1
                        rows.append(row(s,task,method,generator='current_conversation_agent',decorations=dec,proposal_number=n,
                          generation_hypothesis=STRATEGIES[method],provenance='Explicit Agent-authored ordered tuple; no product enumeration; assembler only joins one tuple.'))
                part={'parent':task['name'],'accepted':accepted,'attempts':len(entries),'counts':dict(counts),
                  'stop':'Agent focused-design stop: 26 explicit proposals per parent, covering distinct local hypotheses; no claim of empirical sampling saturation.'}
                stats.append(part);save(OUT/target/method/'direct_trace'/f'{task["id"]}.json',{'strategy':STRATEGIES[method],'information_isolation':False,'proposals':trace})
            assert 100<=len(rows)<=1000,(target,method,len(rows))
            save(pool_path(target,method),{'target':target,'method':method,'rows':rows,'stats':stats,
              'execution_mode':'current_agent_direct_design','strict_ablation':False,'external_llm_calls':0})
            manifest.append({'target':target,'method':method,'accepted':len(rows),'proposed':sum(x['attempts'] for x in stats)})
    save(OUT/'trace/direct_design_manifest.json',{'author':'current conversation Agent','strategies':STRATEGIES,'source_sha256':digest(__file__),'pools':manifest,
      'limitations':['Single informed context; not a blinded C/D/E information ablation.','26 explicit proposals per parent; smaller generation budget than neural routes, compare equal-N as well.']})
    p=read(OUT/'protocol.json');p.update(execution_mode='current_agent_local_design_and_rule_assisted_review',strict_information_ablation=False,external_project_llm_calls=0,external_llm_enabled=False,
      direct_generation_stop='26 explicit Agent-authored proposals per parent; focused design budget, not measured saturation',initial_review_mode='Agent-authored chemical policy applied locally, followed by candidate inspection',
      full_review_mode='Agent-authored evidence-specific policy applied locally, followed by inspection of final selections')
    save(OUT/'protocol.json',p);save(OUT/'execution_status.json',{'status':'local_direct_completion_in_progress','external_llm_required':False,'strict_ablation':False})
    emit(manifest)
if __name__=='__main__':main()
