"""Dependency order only. Importing this module does not touch the data or dispatch a job."""
from dataclasses import dataclass
@dataclass(frozen=True)
class Step:
    path:str
    arguments:tuple=()
    checks:tuple=()
    label:str=''
MIMIC=tuple('icu/'+k+'.csv.gz' for k in 'icustays chartevents d_items inputevents outputevents procedureevents'.split())+tuple('hosp/'+k+'.csv.gz' for k in 'patients admissions diagnoses_icd labevents services transfers'.split())
EICU=tuple(k+'.csv.gz' for k in 'patient intakeOutput treatment medication infusionDrug nurseCare nurseAssessment nurseCharting'.split())+('SHA256SUMS.txt',)
def plan():
    m=[]
    def make(folder,label):
        def append(name,args='',check=''):
            m.append(Step(folder+'/'+name+'.py',tuple(args.split()),tuple(check.split()),label))
        return append
    src=make('work/sources','source')
    src('check/independent',check='work/sources/check/aggregate.json')
    for s in ['start','prior','windows']:src(s,check='work/sources/'+s+'.json')
    src('eicu/eicu_audit','{EICU}','work/sources/eicu/eicu_audit.json')
    a=make('work/ruleset','rules')
    for k,r in [('rules/rules','rules/aggregates.json'),('tube/tube','tube/status_72.json tube/discordance.json'),('tube/paired','tube/paired.json'),('tube/joint_sql','tube/joint_sql.json'),('physio','physio.json'),('cov/audit_cov','cov/cov_audit.json')]:
        a(k,check=' '.join('work/ruleset/'+z for z in r.split()))
    f=make('work/cohort','cohort')
    f('process/run',check='work/cohort/process/reconciliation.json')
    f('base/sql_baseline','charts labs profile therapy')
    f('base/stream_large','chart');f('base/stream_large','lab')
    f('base/stream_rest','profile therapy')
    f('base/reconcile',check='work/cohort/base/baseline.json work/cohort/base/checks.tsv')
    f('bundle',check='work/cohort/scripts.sha256 work/cohort/checks_all.tsv')
    d=make('process_checks/paired','process')
    for arm in ('sql','py'):
        d('prepare','batch '+arm);d('phen',arm)
    for key in 'summarize windows cross phase addon selection bounds confirm'.split():d(key)
    o=make('time_windows/paired','phase')
    o('core','before');o('core','sql');o('core','py')
    o('phase');o('sweep',check='time_windows/checks/sweep.csv');o('core','after')
    t=make('estimation/local','association')
    t('prepare',check='estimation/verify/rehydration.json estimation/verify/design.json')
    t('bridge',check='estimation/verify/bridge.json')
    t('fit',check='estimation/local/attempts.jsonl estimation/results/profile.json')
    t('describe',check='estimation/results/margins.json')
    t('sens',check='estimation/results/sensitivity.json')
    t('numericcheck',check='estimation/results/coding_check.json')
    t('tally',check='estimation/results/combined.json')
    b=make('crosschecks/control','trace')
    b('flow',check='crosschecks/verification/flow.csv')
    b('baseline',check='crosschecks/private/baseline.csv')
    b('process','paired','crosschecks/private/results_paired/pairs.csv')
    make('estimation/local','support_audit')('trace',check='estimation/results/failure_audit.json')
    return m
def locations(root):
    files={}
    for prefix,under in [('analysis','work/'),('replay/tree','')]:
        folder=root/prefix
        for p in sorted(folder.rglob('*')):
            if not p.is_file():continue
            rel=under+p.relative_to(folder).as_posix()
            if rel in files:raise ValueError('Runtime collision')
            files[rel]=p.relative_to(root).as_posix()
    return files
