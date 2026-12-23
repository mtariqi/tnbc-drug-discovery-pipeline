# ==============================================================================
# Project     : tnbc-drug-discovery-pipeline
# File        : workflow/tnbc/survival_audit.py
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

"""Reconstruct historical breast cancer survival statistics from processed tables."""
import sys
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test, proportional_hazard_test
from lifelines.utils import restricted_mean_survival_time

def run(clinical, expression, archive, matrix, output, summary):
    c = pd.read_csv(clinical, index_col="bcr_patient_barcode")
    x = pd.read_csv(expression, index_col=0)
    ref = pd.read_table(archive, index_col='kinase_id')
    a = pd.read_table(matrix, index_col='kinase_id').loc[ref.index]
    if not (c.index.is_unique and x.index.is_unique and len(ref)==90 and ref.index.is_unique):
        raise ValueError('Check patient duplicates and gene panel')
    c['event'] = c.vital_status.str.lower().eq('dead').astype(int)
    c['time'] = c.days_to_death.where(c.event.eq(1), c.days_to_last_follow_up)/30.4375
    c['stage'] = c.ajcc_pathologic_stage.str.extract('(IV|III|II|I)', expand=False).map({'I':1,'II':2,'III':3,'IV':4})
    c['age'] = c.age_at_index
    m = c.dropna(subset=['time']).join(x, how='inner')
    print(len(c),len(x),len(m),m.event.sum(),m.vital_status.value_counts(dropna=False),m.time.min(),m.time.max(),(m.time<=0).sum())
    rows = []
    for gene in ref.index:
        d = m[['time','event',gene,'stage','age']].dropna(subset=[gene])
        high = d[gene] > d[gene].median()
        u,v = d[high],d[~high]
        lr = logrank_test(u.time,v.time,u.event,v.event).p_value
        def rmst(group):
            return restricted_mean_survival_time(KaplanMeierFitter().fit(group.time,group.event),t=d.time.max())
        z = d.dropna()
        fit = CoxPHFitter().fit(z,'time','event')
        ph = proportional_hazard_test(fit,z,time_transform='rank').summary.p
        r = fit.summary.loc[gene]
        extra = {}
        for tag, data, strata in [('strat', z, 'stage'), ('positive',z[z.time>0],None),
                                  ('both',z[z.time>0],'stage')]:
            model = CoxPHFitter().fit(data,'time','event',strata=strata)
            diag = proportional_hazard_test(model,data,time_transform='rank').summary.p
            extra.update({tag+'_hr':model.hazard_ratios_[gene], tag+'_p':model.summary.loc[gene,'p'],
                          tag+'_ph_age':diag.age, tag+'_ph_gene':diag[gene]})
            if strata is None:
                extra['positive_ph_stage'] = diag.stage
        w = d[d.time>0]
        sel = w[gene]>w[gene].median()
        extra['positive_logrank'] = logrank_test(w.time[sel],w.time[~sel],w.event[sel],w.event[~sel]).p_value
        rows.append(dict(**extra,kinase_id=gene,n=len(d),events=d.event.sum(),n_cox=len(z),events_cox=z.event.sum(),
                         high=len(u),low=len(v),logrank_p=lr,cox_hr=r['exp(coef)'],cox_hr_ci_low=r['exp(coef) lower 95%'],
                         cox_hr_ci_high=r['exp(coef) upper 95%'],cox_p=r.p,cox_concordance=fit.concordance_index_,
                         ph_gene=ph[gene],ph_stage=ph.stage,ph_age=ph.age,ph_assumption_ok=bool((ph>.05).all()),
                         rmst_diff_months=rmst(u)-rmst(v)))
    res = pd.DataFrame(rows).set_index('kinase_id')
    for k in ['logrank_p','cox_p','ph_gene','strat_p','positive_p','both_p','positive_logrank','both_ph_gene']:
        res[k+'_bh'] = false_discovery_control(res[k])
    res['baseline'] = a.CTS
    res['no_survival'] = (.3*a.centrality_norm+.25*a.essentiality_norm+.2*a.druggability_norm)/.75
    errors = {k:float((res[k]-ref[k]).abs().max()) for k in ref if k!='ph_assumption_ok'}

    if (not np.isfinite(res.to_numpy(dtype=float)).all() or ref.isna().any().any()
            or max(errors.values())>1e-8 or not res.ph_assumption_ok.equals(ref.ph_assumption_ok)
            or not np.allclose(res[['cox_hr','logrank_p']],a[['cox_hr','logrank_p']],atol=1e-10,rtol=0)):
        raise ValueError('Survival reference mismatch')
    info = dict(status='PASS',scope='Numerical reproduction only',max_errors=errors,
                negative=int((m.time<0).sum()),zero=int((m.time==0).sum()),
                nonpositive_deaths=int(m.loc[m.time<=0,'event'].sum()),
                horizon_months=m.time.max(),positive_n=len(w),positive_events=int(w.event.sum()),
                positive_cox_n=len(data),positive_cox_events=int(data.event.sum()),
                flagged={k:int((res[k]<.05).sum()) for k in res if '_ph_' in k or k.startswith('ph_') and k!='ph_assumption_ok'},
                hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                        [clinical,expression,archive,matrix,Path(__file__)]})
    for key in ['logrank_p','cox_p','strat_p','positive_p','both_p','positive_logrank']:
        info[key]=res.index[res[key+'_bh']<.05].tolist()
    for tag,hr,pv in [('strat','strat_hr','logrank_p'),('positive','positive_hr','positive_logrank'),
                      ('both','both_hr','positive_logrank'),('adjusted','cox_hr','logrank_p_bh'),
                      ('original','cox_hr','logrank_p')]:
        raw=np.sign(res[hr]-1)*-np.log10(res[pv].clip(lower=1e-300))
        score=(raw-raw.min())/(raw.max()-raw.min())
        res[tag+'_cts']=res.no_survival*.75+.25*score
    if not np.allclose(res.original_cts,res.baseline,atol=1e-10,rtol=0):
        raise ValueError('CTS mismatch')
    for k in ['no_survival','strat_cts','positive_cts','both_cts','adjusted_cts']:
        info[k]=dict(rho=res[k].corr(res.baseline,method='spearman'),
                     top3=res[k].nlargest(3).index.tolist(),
                     overlap=[len(set(res[k].nlargest(n).index)&set(res.baseline.nlargest(n).index)) for n in [10,20]])
    output.parent.mkdir(parents=True,exist_ok=True)
    res.to_csv(output,sep='\t')
    summary.write_text(json.dumps(info,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
