"""Soluble-solids accounting scenarios, not calibrated tomato forecasts.
Assume equivalent juice fraction and stable non-sugar soluble solids per fruit.
B1 = B0 * ((1-f) + f*g)/m.
Published hexose response multipliers are sensitivity inputs, not allele effects.
"""
import csv,itertools,math
from pathlib import Path
out=Path(__file__).parent
rows=[]
for b,f,m in itertools.product([8,10,12,13.1,14.2],[.6,.75,.9,1.],[.8,1.,1.2]):
    g=(20*m/b-(1-f))/f
    rows.append([b,f,m,g,100*(g-1)])
with (out/'target_requirements.csv').open('w') as h:
    w=csv.writer(h);w.writerow(['baseline_brix','sugar_fraction_assumed','mass_ratio','required_sugar_mass_ratio','required_sugar_mass_increase_pct']);w.writerows(rows)
sc=[]
for b,f in itertools.product([10,12,13.1,14.2],[.6,.75,.9,1.]):
    for name,c,m in [('carrier_only',1.07,1.07),('pH_only',1.31,1.17),('complete_overlap',1.31,1.17),('multiplicative_sensitivity',1.31*1.07,1.17*1.07)]:
        g=c*m;pred=b*((1-f)+f*g)/m;sc.append([b,f,name,c,m,g,pred,20-pred])
with (out/'sensitivity_scenarios.csv').open('w') as h:
    w=csv.writer(h);w.writerow(['baseline_brix','sugar_fraction_assumed','scenario','hexose_concentration_ratio','fresh_mass_ratio','sugar_mass_ratio','illustrative_brix','gap_to_20']);w.writerows(sc)
assert math.isclose((20/12-.25)/.75,1.888888888888889)
assert all(math.isclose(b*((1-f)+f*g)/m,20) for b,f,m,g,_ in rows)
