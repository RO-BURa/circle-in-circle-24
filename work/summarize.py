# Collect the run logs of results/A and results/B into results/SUMMARY.md (run from the repository root).
import glob, re, collections
def num(k,l):
    m=re.search(k+r' (\d+)',l); return int(m.group(1)) if m else 0
rows=collections.OrderedDict()
def add(key,kind,line):
    r=rows.setdefault(key,collections.Counter()); r['logs']+=1
    if kind=='coupledA': r['nodes']+=num('nodes',line); r['fail']+=num('fail',line)
    elif kind=='coupledB': r['nodes']+=num('nodes',line); r['fail']+=num('fail',line)
    else:
        r['boxes']+=num('boxes',line); r['accepted']+=num('accepted',line); r['targetwords']+=num('targetwords',line); r['fail']+=num('failwords',line); r['words']=num('words',line)
for f in sorted(glob.glob('results/A/logA_coupled_m*.txt')):
    for l in open(f):
        if l.startswith('SUMMARY'): add(('A','coupled',num('m=',l.replace('m=','m= '))),'coupledA',l)
for f in sorted(glob.glob('results/B/logBC_m*.txt')):
    for l in open(f):
        if l.startswith('CHECKC'): add(('B','coupled',num('m=',l.replace('m=','m= '))),'coupledB',l)
for f in sorted(glob.glob('results/A/logA_m14_*.txt')):
    for l in open(f):
        if l.startswith('SUMMARY'): add(('A','word',14),'word',l)
for f in sorted(glob.glob('results/B/logB_m14_*.txt')):
    for l in open(f):
        if l.startswith('CHECK '): add(('B','word',14),'word',l)
out=['# 실행 결과 요약 (n = 24)','','## 묶음 탐색 (m = 4..13)','','| m | A 마디 | A 실패 | B 마디 | B 실패 |','|---|---|---|---|---|']
tA=tB=0
for m in range(4,14):
    a=rows.get(('A','coupled',m),{}); b=rows.get(('B','coupled',m),{})
    tA+=a.get('nodes',0); tB+=b.get('nodes',0)
    out.append(f"| {m} | {a.get('nodes',0):,} | {a.get('fail',0)} | {b.get('nodes',0):,} | {b.get('fail',0)} |")
out+=['',f'마디 합계: A {tA:,}, B {tB:,}','','## 단어별 탐색 (m = 14)','','| | 단어 | 상자 | 목표형 단어 | 수용 상자 | 실패 단어 | 기록 수 |','|---|---|---|---|---|---|---|']
for who in 'AB':
    r=rows.get((who,'word',14),{})
    out.append(f"| {who} | {r.get('words',0)} | {r.get('boxes',0):,} | {r.get('targetwords',0)} | {r.get('accepted',0):,} | {r.get('fail',0)} | {r.get('logs',0)} |")
open('results/SUMMARY.md','w').write('\n'.join(out)+'\n'); print('\n'.join(out))
