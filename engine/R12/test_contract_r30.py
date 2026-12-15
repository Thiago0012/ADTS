"""Evidence gate tests on synthetic records, not molecular verification."""
import bootstrap_r12
import copy,json
import numpy as np
from energy_r23 import model,ledger,TERMS
from contract_r30 import validate_gradient,saddle_status,frequency_status,minimum_status
spec=model('hf');terms=dict.fromkeys(TERMS,0.);terms['one_electron']=-1.
g=np.zeros((2,3));r=dict(E=-1.,energy_ledger=ledger(terms,-1.,spec),residual=1e-10,density_trace=2.,S2=0.,gradient_norm=0.,gradient_components={k:g.tolist() for k in ('one_body_Pulay_and_nuclear','two_body','xc','solvent')})
checks={}
def reject(name,mutation):
    a=copy.deepcopy(r);mutation(a)
    try:validate_gradient(a,g,g.shape,2,spec)
    except (RuntimeError,ValueError,KeyError):checks[name]=True
    else:checks[name]=False
validate_gradient(r,g,g.shape,2,spec);checks['valid_evidence']=True
reject('missing_zero_component',lambda a:a['gradient_components'].pop('xc'))
reject('unexpected_component',lambda a:a['gradient_components'].update(other=g.tolist()))
reject('wrong_units',lambda a:a['energy_ledger'].update(units='kcal/mol'))
reject('negative_residual',lambda a:a.update(residual=-1e-9))
reject('negative_spin',lambda a:a.update(S2=-1.))
reject('wrong_norm',lambda a:a.update(gradient_norm=1.))
reject('invalid_norm',lambda a:a.update(gradient_norm=float('nan')))
c=dict(kind='index1',index=1,stationary=True,near_zero=0,gradient_norm=1e-7,certification='independent_numerical_hessian',eigenvalues=[-.01,.04],frequencies_cm1=[-514.0487,1028.0974],vibrational_dimension=2)
checks['saddle_valid']=saddle_status(c,1e-5)=='index1_nuclear'
for name,update in [('dimension',{'vibrational_dimension':3}),('wrong_sign_frequency',{'frequencies_cm1':[514.0487,1028.0974]}),('wrong_index',{'index':0}),('zero_curvature',{'eigenvalues':[-.01,0.],'frequencies_cm1':[-514.0487,0.],'near_zero':1})]:
    checks['saddle_reject_'+name]=saddle_status(dict(c,**update),1e-5)=='saddle_not_confirmed'
checks['stationary_flag_inconsistent']=frequency_status(dict(c,gradient_norm=1.),1e-5)=='frequencies_inconclusive'
checks['not_a_minimum']=minimum_status(c,1e-5,True)=='inconclusive'
checks['minimum_valid']=minimum_status(dict(c,kind='minimum',index=0,eigenvalues=[.01,.04],frequencies_cm1=[514.0487,1028.0974]),1e-5,True)=='minimum_nuclear'
print(json.dumps(dict(checks=checks,passed=sum(checks.values()),total=len(checks)),indent=2));assert all(checks.values())
