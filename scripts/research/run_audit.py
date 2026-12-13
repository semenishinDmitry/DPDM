#!/usr/bin/env python3
"""Independent scientific validation and replay. CPU only; SciPy references.
Usage: .venv/bin/python scripts/research/run_audit.py --output docs/research/validation/audited
Outputs are never silently overwritten. Numerical kernels are probed from C++;
SciPy pair trajectories and chemistry are independent implementations.
"""
import argparse,csv,hashlib,json,math,os,subprocess
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2]


def write_csv(path,rows):
    with path.open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'docs/research/validation/audited')
    parser.add_argument('--exe',type=Path,default=ROOT/'build-research-cpu/dustppd')
    parser.add_argument('--legacy-exe',type=Path,default=ROOT/'build/dustppd')
    args=parser.parse_args();out=args.output.resolve();out.mkdir(parents=True,exist_ok=False)
    probe=out/'audit_probe'
    subprocess.run(['c++','-O2','-std=c++20','-I'+str(ROOT/'include'),str(ROOT/'tests/scientific/audit_probe.cpp'),str(ROOT/'build-research-cpu/libdpd_dust.a'),str(ROOT/'build-research-cpu/libdpd_ode.a'),'-pthread','-o',str(probe)],check=True)
    def call(mode,*values):
        result=subprocess.run([str(probe),mode]+[str(v) for v in values],text=True,capture_output=True,check=True)
        return json.loads(result.stdout)
    manifest={'reference_solver':'SciPy '+__import__('scipy').__version__,'git_revision':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),'commands':[]}
    replay={}
    for phase,exe in [('before',args.legacy_exe),('after',args.exe)]:
        if not exe.exists():
            manifest[phase+'_unavailable']=str(exe);continue
        manifest[phase+'_binary_sha256']=hashlib.sha256(exe.read_bytes()).hexdigest()
        replay[phase]={}
        for name in ['magnetic_traps','alma_settling','dipole_coagulation','mhd_ensembles','dust_ionization']:
            target=out/phase/name
            config_name='alma_settling_historical' if name=='alma_settling' else name
            command=[str(exe.resolve()),'research',str(ROOT/'configs/research'/f'{config_name}.toml'),'-o',str(target)]
            result=subprocess.run(command,capture_output=True,text=True)
            manifest['commands'].append({'argv':command,'returncode':result.returncode})
            if result.returncode:raise RuntimeError(result.stderr)
            replay[phase][name]=json.loads((target/'summary.json').read_text())
    physical=out/'irradiated_settling'
    subprocess.run([str(args.exe.resolve()),'research',str(ROOT/'configs/research/alma_settling.toml'),'-o',str(physical)],check=True,stdout=subprocess.DEVNULL)
    # C: mass-grid, step, velocity sensitivity. Same total mass range at every q.
    coag=[]
    for q in [2.,1.5,1.25,1.125]:
        for fraction in [0.,.1]:
            value=call('coag',q,.005,10,fraction)
            coag.append({'q':q,'step_fraction':.005,'speed_cms':10,'magnetic_fraction':fraction,**value})
    for step in [.1,.05,.01,.002]:
        for fraction in [0.,.1]:
            coag.append({'q':1.5,'step_fraction':step,'speed_cms':10,'magnetic_fraction':fraction,**call('coag',1.5,step,10,fraction)})
    for speed in [1.,3.,30.,100.]:
        for fraction in [0.,.1]:
            coag.append({'q':1.5,'step_fraction':.005,'speed_cms':speed,'magnetic_fraction':fraction,**call('coag',1.5,.005,speed,fraction)})
    write_csv(out/'coagulation_convergence.csv',coag)
    # C: independent integration of the relative orbit in U=-C/r^3.
    # R_contact=1, reduced mass=1, v_inf=1. Fixed transverse dipoles give
    # repulsion (parallel) or attraction (antiparallel); no spin dynamics.
    pair=[]
    def collision(C,b,rtol=1e-9):
        far=40.; speed=math.sqrt(1+2*C/far**3); y=b/speed
        if y>=far:return False,0.
        initial=[-math.sqrt(far*far-y*y),y,speed,0]
        def rhs(t,s):
            r=np.hypot(s[0],s[1]);acc=-3*C*np.array(s[:2])/r**5
            return [s[2],s[3],*acc]
        def contact(t,s):return np.hypot(s[0],s[1])-1
        contact.terminal=True;contact.direction=-1
        def escape(t,s):return np.hypot(s[0],s[1])-far*1.01
        escape.terminal=True;escape.direction=1
        sol=solve_ivp(rhs,(0,300),initial,method='DOP853',rtol=rtol,atol=rtol*1e-2,events=[contact,escape],max_step=.025)
        if not sol.success:raise RuntimeError(sol.message)
        r0=np.hypot(*initial[:2]);E0=.5*(initial[2]**2+initial[3]**2)-C/r0**3
        rf=np.hypot(sol.y[0,-1],sol.y[1,-1]);Ef=.5*np.sum(sol.y[2:,-1]**2)-C/rf**3
        return bool(len(sol.t_events[0])),abs(Ef-E0)/E0
    for C in [0.,.1,1.,10.,-.1,-1.]:
        predicted=math.sqrt(3*C**(2/3)) if C>1 else math.sqrt(max(0,1+2*C))
        for ratio in [.98,1.02]:
            b=predicted*ratio if predicted else .01
            hit,error=collision(C,b)
            expected=bool(predicted and ratio<1)
            pair.append({'C':C,'b':b,'b_analytic':predicted,'captured':int(hit),'expected':int(expected),'relative_energy_error':error})
            assert hit==expected,(C,b,hit,expected)
    write_csv(out/'pair_trajectories.csv',pair)
    # E: independent three-equation solve in log ne, log ni, negative potential x.
    chemistry=[]; kB=1.380649e-16;e=4.80320471e-10;me=9.1093837015e-28;amu=1.66053906660e-24
    T=100.;S=1e-5;alpha=3e-6;ve=math.sqrt(8*kB*T/(math.pi*me));vi=math.sqrt(8*kB*T/(math.pi*29*amu))
    for a,ng in [(1e-3,1e-5),(1e-3,1e-4),(1e-3,1e-3),(1e-5,1.),(1e-5,100.)]:
        cpp=call('chem',a,ng)
        def equations(y):
            ne,ni=np.exp(y[:2]);x=y[2];Q=ng*a*kB*T/e**2*x;ke=ng*math.pi*a*a*ve*np.exp(-x);ki=ng*math.pi*a*a*vi*(1+x)
            return [(alpha*ne*ni+ne*ke)/S-1,(alpha*ne*ni+ni*ki)/S-1,(ni-ne-Q)/(ni+ne+Q)]
        # Start from an independent dust-free abundance and modest negative phi.
        fit=least_squares(equations,[math.log(math.sqrt(S/alpha)),math.log(math.sqrt(S/alpha)),1.],bounds=([-40,-40,0],[40,40,10]),xtol=1e-13,ftol=1e-13,gtol=1e-13,max_nfev=3000)
        residual=max(abs(np.array(equations(fit.x))))
        assert residual<1e-8,(a,ng,residual)
        ref=np.exp(fit.x[:2]);err=max(abs(cpp['ne']/ref[0]-1),abs(cpp['ni']/ref[1]-1))
        assert err<1e-7,err
        chemistry.append({'radius_cm':a,'grain_cm3':ng,**cpp,'reference_ne':ref[0],'reference_ni':ref[1],'reference_potential':-fit.x[2],'relative_species_error':err,'reference_residual':residual})
    write_csv(out/'chemistry_reference.csv',chemistry)
    # B: deterministic grid, time, duration and independent sampling units.
    settling=[]
    for cells in [41,81,161,321]:
        settling.append({'study':'space','cells':cells,'dt_relax':.01,'duration_relax':20,'paths':0,'seed':0,**call('settle',cells,.01,20,0)})
    for dt in [.2,.1,.05,.025]:
        settling.append({'study':'time','cells':321,'dt_relax':dt,'duration_relax':2,'paths':0,'seed':0,**call('settle',321,dt,2,0)})
    for end in [2.,5.,10.,20.]:
        settling.append({'study':'duration','cells':161,'dt_relax':.01,'duration_relax':end,'paths':0,'seed':0,**call('settle',161,.01,end,0)})
    for paths in [1000,4000,16000]:
        for seed in [11,23,37,41]:
            settling.append({'study':'ensemble','cells':161,'dt_relax':.005,'duration_relax':10,'paths':paths,'seed':seed,**call('settle',161,.005,10,paths,seed)})
    # Ensure rectangular CSV with missing SDE columns explicit (not fake zeros).
    fields=set().union(*(r.keys() for r in settling));fields=list(settling[0])+sorted(fields-set(settling[0]))
    with (out/'settling_convergence.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(settling)
    # D: manufactured x=(1+t/2)^2, v=1+t/2, u(x)=sqrt(x)+tau/2.
    transport=[]
    for cells in [17,33,65,129]:transport.append({'study':'space','cells':cells,'dt':.0002,**call('transport',cells,.0002)})
    for dt in [.1,.05,.025,.0125]:transport.append({'study':'time','cells':4097,'dt':dt,**call('transport',4097,dt)})
    write_csv(out/'transport_convergence.csv',transport)
    # E: chemistry/induction output-step refinement of the actual configured loop.
    feedback=[]; source=(ROOT/'configs/research/dust_ionization.toml').read_text()
    for outputs in [20,40,80,160]:
        cfg=out/f'feedback_{outputs}.toml';cfg.write_text(source.replace('outputs = 40',f'outputs = {outputs}'))
        target=out/f'feedback_{outputs}'
        subprocess.run([str(args.exe.resolve()),'research',str(cfg),'-o',str(target)],check=True,stdout=subprocess.DEVNULL)
        with (target/'diagnostics.csv').open() as f:last=list(csv.DictReader(f))[-1]
        feedback.append({'outputs':outputs,**{k:float(last[k]) for k in ['electron_cm3','eta_O_cm2_s','B_rms_G','B_fixed_rms_G','min_abs_mean_charge']}})
    write_csv(out/'feedback_convergence.csv',feedback)
    manifest['replay_summaries']=replay
    manifest['convergence_summary']={'pair_cases':len(pair),'max_pair_energy_error':max(r['relative_energy_error'] for r in pair),'max_chemistry_species_error':max(r['relative_species_error'] for r in chemistry)}
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    # Figures are based only on the CSV values calculated above.
    figures=ROOT/'docs/research/monograph/figures';figures.mkdir(parents=True,exist_ok=True)
    def save(fig,name):
        fig.savefig(figures/(name+'.svg'),bbox_inches='tight');fig.savefig(out/(name+'.png'),dpi=150,bbox_inches='tight');plt.close(fig)
    fig,ax=plt.subplots(figsize=(6.5,4));space=[r for r in settling if r['study']=='space'];ax.loglog([1/r['cells'] for r in space],[abs(r['fv']/r['exact']-1) for r in space],'o-',label='FV / zero-flux quadrature');ax.set(xlabel='1 / cells',ylabel='Relative RMS-height error');ax.legend();ax.grid();save(fig,'settling_convergence')
    fig,axes=plt.subplots(1,2,figsize=(9,3.6));
    for study,ax in zip(['space','time'],axes):
        data=[r for r in transport if r['study']==study];ax.loglog([1/r['cells'] if study=='space' else r['dt'] for r in data],[r['error'] for r in data],'o-');ax.set(xlabel='1 / cells' if study=='space' else 'dt [s]',ylabel='Position error [cm]',title=study);ax.grid()
    save(fig,'transport_convergence')
    fig,ax=plt.subplots(figsize=(6.5,4));
    for q in [2.,1.5,1.25,1.125]:
        data=[r for r in coag if r['q']==q and r['step_fraction']==.005 and r['speed_cms']==10];base=next(r['mean_mass'] for r in data if r['magnetic_fraction']==0);mag=next(r['mean_mass'] for r in data if r['magnetic_fraction']==.1);ax.plot(q,mag/base,'o',color='C0')
    ax.set(xlabel='Adjacent mass-pivot ratio',ylabel='Magnetic / nonmagnetic mean mass',title='Locked attractive configuration; step fraction 0.005');ax.grid();save(fig,'coagulation_convergence')
    fig,ax=plt.subplots(figsize=(6.5,4));ax.plot([r['outputs'] for r in feedback],[r['B_rms_G'] for r in feedback],'o-',label='Evolving chemistry');ax.plot([r['outputs'] for r in feedback],[r['B_fixed_rms_G'] for r in feedback],'s--',label='Frozen chemistry');ax.set(xlabel='Population / chemistry output intervals',ylabel='Final RMS B [G]');ax.legend();ax.grid();save(fig,'feedback_convergence')
    print(json.dumps(manifest['convergence_summary'],indent=2))


if __name__=='__main__':main()
