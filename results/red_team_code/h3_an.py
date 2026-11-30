import sys, json, numpy as np, pandas as pd
sys.path.insert(0,'/home/claude/mm/mri_sampling/results/code')
import h3_sim as H
df = pd.read_csv('/home/claude/mm/mri_sampling/results/tables/h3_sim_metrics.tsv', sep='\t')
res, d = H.analyse(df, H.NS_CONF)
for N in H.NS_CONF:
    r = res[N]
    worst = max(r['per_w'].items(), key=lambda kv: kv[1]['p_tost'])
    rel = {w: round(v['rel_diff'],3) for w,v in r['per_w'].items()}
    print(N, r['Zaremba'], 'p_N=%.3g p_holm=%.3g equiv=%s'%(r['p_N'], r['p_N_holm'], r['equivalent']), ' worst w=', worst[0], 'rel_diff', round(worst[1]['rel_diff'],4))
    print('   rel diff (Z/GA-1) by w:', rel)
print('all_equivalent', res['all_equivalent'])
print(json.dumps(res['ratio_to_GA_by_family'], indent=0))
d.to_csv('h3_mean_by_condition_redteam.tsv', sep='\t', index=False)
