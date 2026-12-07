"""Reimplementation from the submitted December 2026 report; not the original source."""
import numpy as np
from scipy.linalg import expm
from itertools import product
from pathlib import Path
import csv

M=np.array([1.,1.4]); K=np.array([2.,3.]); C=np.array([.35,.45])
GAINS=np.array([[1.,.8],[5.,2.],[14.,4.]])
Q=np.diag([8.,.3,8.,.3]); R=.12*np.eye(2); QF=2*Q
X0=np.array([.7,0.,-.35,0.,1.]); MODES=np.array(list(product(range(3),repeat=2)))
PATHS=np.array(list(product(range(9),repeat=5)),dtype=np.int8)
SW=(MODES[PATHS[:,0]]!=1).sum(axis=1)+(MODES[PATHS[:,1:]]!=MODES[PATHS[:,:-1]]).sum(axis=(1,2))
FIXED=np.where(np.all(PATHS==PATHS[:,:1],axis=1))[0]
ALPHAS=[0,.25,.5,1,2,4]; LAMBDAS=[0,.025,.05,.1,.2,.4,.8,1.6,3.2]
SCENARIOS={'alternating':[(0,0),(5,0),(0,0),(0,-5),(0,0)],'simultaneous':[(0,0),(4,-4),(4,-4),(0,0),(0,0)],'asymmetric':[(0,0),(0,0),(-6,0),(0,2),(0,0)]}
ROOT=Path(__file__).resolve().parent

def plant(alpha):
    A=np.zeros((4,4)); B=np.zeros((4,2)); kc=2*alpha; cc=.5*alpha
    for i in range(2):
        j=1-i; a=2*i; b=2*j
        A[a,a+1]=1; A[a+1,a:a+2]=[-(K[i]+kc)/M[i],-(C[i]+cc)/M[i]]
        A[a+1,b:b+2]=[kc/M[i],cc/M[i]]; B[a+1,i]=1/M[i]
    return A,B

def feedback(mode):
    G=np.zeros((2,4)); G[0,:2]=GAINS[MODES[mode,0]]; G[1,2:]=GAINS[MODES[mode,1]]
    return G

def segment(alpha,force,mode,dt=.025):
    A,B=plant(alpha); G=feedback(mode); F=np.zeros((5,5)); F[:4,:4]=A-B@G; F[:4,4]=B@force
    E=expm(F*dt); W=np.zeros((5,5)); W[:4,:4]=Q+G.T@R@G
    H=np.zeros((5,5)); P=np.eye(5)
    for _ in range(round(1/dt)):
        H+=dt*P.T@W@P; P=E@P
    return P,H,E,G

def enumerate_costs(alpha,scenario,dt=.025):
    # Evaluate all candidate paths using precomputed interval transitions and cost matrices.
    z=X0[None,:].copy(); costs=np.zeros(1)
    for force in SCENARIOS[scenario]:
        segs=[segment(alpha,force,i,dt) for i in range(9)]
        zz=[]; cc=[]
        for P,H,_,_ in segs:
            zz.append(z@P.T); cc.append(costs+np.einsum('ni,ij,nj->n',z,H,z))
        z=np.stack(zz,axis=1).reshape(-1,5); costs=np.stack(cc,axis=1).reshape(-1)
    return costs+np.einsum('ni,ij,nj->n',z[:,:4],QF,z[:,:4])

def trajectory(alpha,scenario,path,lam,dt=.025):
    z=X0.copy(); states=[]; inputs=[]
    for mode,force in zip(path,SCENARIOS[scenario]):
        _,_,E,G=segment(alpha,force,mode,dt)
        for _ in range(round(1/dt)):
            states.append(z[:4].copy()); inputs.append(-G@z[:4]); z=E@z
    x=np.array(states); u=np.array(inputs); state=dt*np.einsum('ni,ij,nj->',x,Q,x); effort=dt*np.sum(u*u); terminal=z[:4]@QF@z[:4]
    modes=MODES[path]; n=int((modes[0]!=1).sum()+(modes[1:]!=modes[:-1]).sum()); phys=state+.12*effort+terminal
    return dict(total_cost=phys+lam*n,physical_cost=phys,state_cost=state,input_squared_integral=effort,terminal_cost=terminal,switches=n,switch_cost=lam*n,position_rms=np.sqrt(np.mean(x[:,[0,2]]**2)),peak_control_force=np.max(np.abs(u)),path=';'.join('/'.join(['LMH'[i] for i in pair]) for pair in modes)),np.vstack([x,z[:4]]),u

def run():
    rows=[]; rep={}; frontier=None
    for scenario in SCENARIOS:
        uncoupled=enumerate_costs(0,scenario)
        for alpha in ALPHAS:
            phys=uncoupled if alpha==0 else enumerate_costs(alpha,scenario)
            if scenario=='alternating' and alpha==2: frontier=[float(phys[SW==n].min()) for n in range(11)]
            for lam in LAMBDAS:
                total=phys+lam*SW
                choices={'fixed':FIXED[np.argmin(total[FIXED])],'ignore_cost':np.argmin(phys),'independent':np.argmin(uncoupled+lam*SW),'joint':np.argmin(total)}
                for strategy,i in choices.items():
                    k,x,u=trajectory(alpha,scenario,PATHS[i],lam)
                    assert np.isclose(k['total_cost'],total[i],atol=1e-9)
                    rows.append(dict(scenario=scenario,alpha=alpha,lambda_=lam,strategy=strategy,**k))
                    if scenario=='alternating' and alpha==2 and lam==.2: rep[strategy]=(k,x,u,PATHS[i])
    return rows,rep,frontier

def save(rows,rep,frontier):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    (ROOT/'results').mkdir(exist_ok=True); (ROOT/'figures').mkdir(exist_ok=True)
    with (ROOT/'results/kpi_sweep.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    with (ROOT/'results/representative_kpis.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['strategy',*next(iter(rep.values()))[0]]); w.writeheader(); w.writerows(dict(strategy=s,**v[0]) for s,v in rep.items())
    t=np.arange(201)*.025
    for s,(k,x,u,p) in rep.items():
        np.savetxt(ROOT/f'results/trajectory_{s}.csv',np.column_stack([t,x,np.vstack([u,[np.nan,np.nan]])]),delimiter=',',header='time_s,q1_m,v1_m_s,q2_m,v2_m_s,u1_N,u2_N',comments='')
    fig,ax=plt.subplots(2,1,sharex=True,figsize=(7,5))
    for s,(_,x,_,_) in rep.items():
        for a,i in zip(ax,[0,2]): a.plot(t,x[:,i],label=s)
    ax[0].legend(); ax[0].set_ylabel('Position 1 (m)'); ax[1].set_ylabel('Position 2 (m)'); ax[1].set_xlabel('Time (s)'); fig.tight_layout(); fig.savefig(ROOT/'figures/position_trajectories.png',dpi=160); plt.close(fig)
    def plot(x,ys,labels,xlabel,ylabel,name,step=False):
        fig,ax=plt.subplots(figsize=(7,4))
        for y,l in zip(ys,labels):
            if step: ax.step(x,y,where='post',label=l)
            else: ax.plot(x,y,'o-',label=l)
        if len(ys)>1: ax.legend()
        ax.set(xlabel=xlabel,ylabel=ylabel); ax.grid(alpha=.2); fig.tight_layout(); fig.savefig(ROOT/f'figures/{name}.png',dpi=160); plt.close(fig)
    r=[r for r in rows if r['scenario']=='alternating' and r['alpha']==2 and r['strategy']=='joint']; plot(LAMBDAS,[[v['switches'] for v in r]],['Joint'],'Switching penalty','Gain changes','switch_count',True)
    plot(range(11),[frontier],['Minimum'],'Gain changes','Physical objective','cost_switch_tradeoff')
    plot(ALPHAS,[[r['total_cost'] for r in rows if r['scenario']=='alternating' and r['lambda_']==.2 and r['strategy']==s] for s in rep],list(rep),'Coupling strength','Total objective','coupling_sensitivity')
    p=MODES[rep['joint'][3]]; plot(range(6),[np.r_[p[:,i],p[-1,i]] for i in range(2)],['Plant 1','Plant 2'],'Time (s)','Gain mode (0=L, 1=M, 2=H)','gain_schedule',True)

if __name__=='__main__':
    rows,rep,frontier=run(); save(rows,rep,frontier)
    for s,v in rep.items(): print(s,v[0])
