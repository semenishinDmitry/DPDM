#!/usr/bin/env python3
"""Vector educational diagrams and plots from explicitly named audit data."""
import csv,json,math,os
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,Ellipse,FancyArrowPatch,FancyBboxPatch
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parents[2];FIG=ROOT/'docs/research/monograph/figures';DATA=ROOT/'docs/research/validation/audited'
EXAMPLES=ROOT/'docs/research/validation/final_examples'
FIG.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
provenance={}
def rows(path):
    def value(v):
        try:return float(v)
        except ValueError:return v
    with path.open() as f:return [{k:value(v) for k,v in r.items() if v!=''} for r in csv.DictReader(f)]
def save(fig,name,source):
    fig.savefig(FIG/(name+'.svg'),bbox_inches='tight');plt.close(fig);provenance[name]=str(source)

def main():
    fig,ax=plt.subplots(figsize=(8,4.5));ax.axis('off');ax.set(xlim=(0,10),ylim=(0,6))
    boxes=[(0.2,4,'Газ и поле'),(3.8,4,'Движение пыли'),(7.1,4,'Размерное\nнаселение'),(7.1,1,'Поверхность\nи химия'),(3.8,1,'Проводимости\nи диффузия'),(.2,1,'Магнитный\nотклик')]
    for x,y,text in boxes:
        ax.add_patch(FancyBboxPatch((x,y),2.3,1,boxstyle='round,pad=.1',facecolor='#e9f0f5',edgecolor='#365c75'));ax.text(x+1.15,y+.5,text,ha='center',va='center')
    for a,b in [((2.6,4.5),(3.7,4.5)),((6.2,4.5),(7,4.5)),((8.25,3.9),(8.25,2.1)),((7,1.5),(6.2,1.5)),((3.7,1.5),(2.6,1.5))]:ax.add_patch(FancyArrowPatch(a,b,arrowstyle='->',mutation_scale=14,linestyle='--' if a==(6.2,4.5) else '-',color='#a85436' if a==(6.2,4.5) else '#365c75'))
    ax.add_patch(FancyArrowPatch((1.35,2.1),(1.35,3.9),arrowstyle='->',mutation_scale=14,linestyle='--',color='#a85436'));ax.text(.1,3,'полная связь\nне решается',fontsize=8)
    save(fig,'processes','Авторская схема реализованных и отсутствующих связей; src/research/*.cpp')
    fig,ax=plt.subplots(figsize=(7.5,4.5));ax.add_patch(Ellipse((0,0),10,2,facecolor='#e8f0f5',edgecolor='#658da4'));ax.add_patch(Ellipse((0,0),9,.35,facecolor='#ba9273',alpha=.65));ax.scatter([0],[0],s=180,c='#dbab3b',marker='*',zorder=4)
    ax.annotate('r',xy=(5.4,0),xytext=(0,0),arrowprops={'arrowstyle':'->'});ax.annotate('z',xy=(0,2),xytext=(0,0),arrowprops={'arrowstyle':'->'});ax.annotate('H',xy=(3,.9),xytext=(3,0),arrowprops={'arrowstyle':'<->'});ax.text(-4.5,.45,'газ');ax.text(-4.5,-.35,'тонкий пылевой слой');ax.set(xlim=(-5.8,5.8),ylim=(-1.7,2.4));ax.axis('off');save(fig,'disk_geometry','Авторская схема цилиндрической геометрии; не масштабная модель')
    fig,axes=plt.subplots(1,3,figsize=(9,3))
    for ax,label,angles in zip(axes,['Осевое притяжение','Поперечное отталкивание','Поперечное притяжение'],[(0,0),(90,90),(90,270)]):
        for x,angle in zip([-1,1],angles):
            ax.add_patch(Circle((x,0),.35,facecolor='#e9f0f5',edgecolor='#365c75'));theta=math.radians(angle);d=np.array([math.cos(theta),math.sin(theta)])*.55;ax.annotate('',xy=np.array([x,0])+d,xytext=np.array([x,0])-d,arrowprops={'arrowstyle':'->','lw':2,'color':'#b45d3d'})
        ax.set(xlim=(-2,2),ylim=(-1.2,1.2),aspect='equal',title=label);ax.axis('off')
    save(fig,'dipoles','Аналитический знак энергии постоянных точечных диполей')
    fig,ax=plt.subplots(figsize=(6.5,4.1));z=np.linspace(-2,2,500);ratio=math.sqrt(1e-4/(1e-4+1e-3*(1+1e-6)))
    ax.plot(np.exp(-z*z/2)/math.sqrt(2*math.pi),z,label='Газ; гауссова гидростатика')
    ax.plot(np.exp(-z*z/(2*ratio*ratio))/(math.sqrt(2*math.pi)*ratio),z,label='Пыль; постоянный St')
    ax.axhline(0,color='gray',lw=.7)
    ax.annotate('',xy=(1.6,.3),xytext=(1.6,1.4),arrowprops={'arrowstyle':'->','color':'#ad633e','lw':2});ax.annotate('',xy=(1.6,-.3),xytext=(1.6,-1.4),arrowprops={'arrowstyle':'->','color':'#ad633e','lw':2})
    ax.annotate('',xy=(1.85,.8),xytext=(1.85,-.8),arrowprops={'arrowstyle':'<->','color':'#3f7da2','lw':2});ax.text(1.6,1.5,'оседание',ha='center',fontsize=8);ax.text(1.9,0,'диффузия',rotation=90,va='center',fontsize=8)
    ax.set(xlim=(0,2.1),xlabel='Нормированная плотность × H',ylabel='z / H');ax.legend(fontsize=8,loc='lower left');ax.grid(alpha=.15);save(fig,'settling_diagram','Аналитическая схема постоянного St=0.001 и alpha_D=0.0001; не наблюдательные данные')
    fig,ax=plt.subplots(figsize=(7,3.5));ax.axis('off');ax.set(xlim=(-.25,10.05),ylim=(0,4))
    for x,y,label in [(0,2.8,'m₁ = m₀'),(0,.8,'m₂ = 2m₀'),(4,1.8,'m = 3m₀'),(7.6,2.8,'2m₀; w = 0.5'),(7.6,.8,'4m₀; w = 0.5')]:
        ax.add_patch(FancyBboxPatch((x,y),2.1,.7,boxstyle='round,pad=.1',facecolor='#e9f0f5',edgecolor='#365c75'));ax.text(x+1.05,y+.35,label,ha='center',va='center',fontsize=9)
    for a,b in [((2.2,3.1),(3.9,2.15)),((2.2,1.15),(3.9,2.15)),((6.2,2.15),(7.5,3.1)),((6.2,2.15),(7.5,1.15))]:ax.add_patch(FancyArrowPatch(a,b,arrowstyle='->',mutation_scale=13,color='#365c75'))
    ax.text(5,.15,'0.5 × 2m₀ + 0.5 × 4m₀ = 3m₀',ha='center',fontsize=10);save(fig,'pivot_diagram','Алгебраический fixed-pivot пример: сохранение массы и числа продуктов на одно слияние')
    # Recompute and save actual representative relative trajectories for the figure.
    trajectory=[];fig,ax=plt.subplots(figsize=(6.5,4.5))
    for C,label in [(1.,'Притяжение'),(0.,'Без магнитной силы'),(-1.,'Отталкивание')]:
        far=6.;b=.8;speed=math.sqrt(1+2*C/far**3);y=b/speed
        def rhs(t,s):
            r=np.hypot(s[0],s[1]);return [s[2],s[3],-3*C*s[0]/r**5,-3*C*s[1]/r**5]
        def contact(t,s):return np.hypot(s[0],s[1])-1
        contact.terminal=True;contact.direction=-1
        def escape(t,s):return np.hypot(s[0],s[1])-6.1
        escape.terminal=True;escape.direction=1
        sol=solve_ivp(rhs,(0,25),[-math.sqrt(far*far-y*y),y,speed,0],rtol=1e-10,atol=1e-12,method='DOP853',max_step=.01,events=[contact,escape]);assert sol.success
        ax.plot(sol.y[0],sol.y[1],label=label)
        trajectory.extend({'C':C,'time':t,'x':x,'y':y} for t,x,y in zip(sol.t,sol.y[0],sol.y[1]))
    with (DATA/'pair_paths.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=['C','time','x','y']);w.writeheader();w.writerows(trajectory)
    ax.add_patch(Circle((0,0),1,facecolor='#cdd8e0',alpha=.5));ax.set(xlim=(-6.2,4),ylim=(-1.5,4),aspect='equal',xlabel='x / R',ylabel='y / R');ax.legend(fontsize=8);ax.grid(alpha=.2);save(fig,'pair_paths',DATA/'pair_paths.csv')
    p=EXAMPLES/'magnetic_traps/diagnostics.csv';r=rows(p);fig,ax=plt.subplots(figsize=(6.5,4))
    for a in sorted({v['a_cm'] for v in r}):
        chosen=[v for v in r if v['a_cm']==a and v['stable']];ax.plot([v['field_G'] for v in chosen],[v['r_au'] for v in chosen],'o-',label=f'a={a:g} см')
    ax.set(xlim=(-.15,6.6),xlabel='Нормировка B(1 а.е.) [G]',ylabel='Устойчивый радиус [а.е.]');ax.text(6,.12,'нет устойчивых\nкорней',transform=ax.get_xaxis_transform(),ha='right',fontsize=9);ax.legend();ax.grid(alpha=.2);save(fig,'traps',p)
    p=EXAMPLES/'dipole_coagulation/diagnostics.csv';r=rows(p);fig,ax=plt.subplots(figsize=(6.5,4))
    for f in sorted({v['magnetic_fraction'] for v in r}):
        chosen=[v for v in r if v['magnetic_fraction']==f];ax.plot([v['time_s'] for v in chosen],[v['mean_mass_g'] for v in chosen],label=f'f={f:g}')
    ax.set(xlabel='Время [с]',ylabel='Средняя масса [г]');ax.legend();ax.grid(alpha=.2);save(fig,'growth',p)
    p=ROOT/'docs/research/validation/irradiated_settling/diagnostics.csv';r=rows(p);fig,ax=plt.subplots(figsize=(7,4.5))
    for a in sorted({v['a_cm'] for v in r}):
        low=[v for v in r if v['a_cm']==a and v['gas_density_factor']==.5];high=[v for v in r if v['a_cm']==a and v['gas_density_factor']==2]
        ax.fill_between([v['alpha_diffusion'] for v in low],[v['H_exact_au'] for v in low],[v['H_exact_au'] for v in high],alpha=.13,label=f'a={a:g} см; Σ ×0.5-2')
    nominal=[v for v in r if v['a_cm']==.01 and v['gas_density_factor']==1]
    ax.plot([v['alpha_diffusion'] for v in nominal],[v['H_exact_au'] for v in nominal],'o-',label='Квадратура; a=0.01 см')
    ax.plot([v['alpha_diffusion'] for v in nominal],[v['H_fv_au'] for v in nominal],'x',label='Конечные объёмы')
    ax.errorbar([v['alpha_diffusion'] for v in nominal],[v['H_sde_au'] for v in nominal],yerr=[1.96*v['sde_sigma_au'] for v in nominal],fmt='s',label='SDE, прибл. 95%')
    ax.axhline(.5,color='k',ls='--',label='Опубликованная верхняя граница');ax.set(xscale='log',xlabel='Параметр диффузии αD',ylabel='Геометрическая высота Hd [а.е.]');ax.legend(fontsize=8);ax.grid(alpha=.2);save(fig,'alma',p)
    source=ROOT/'docs/research/monograph/14_experiments.md';text=source.read_text()
    if True:
        table='\n'.join(f"| {v['alpha_diffusion']:g} | {v['H_exact_au']:.5f} | {v['H_fv_au']:.5f} |" for v in nominal);import re
        text=text.replace('ALMA_ROWS',table)
        text=re.sub(r'(TABLE\|alma-results\|[^\n]*\n\|[^\n]*\n)(?:\|[^\n]*\n)+',lambda m:m[1]+table+'\n',text)
        source.write_text(text)
    p=EXAMPLES/'mhd_ensembles/diagnostics.csv';r=rows(p);fig,ax=plt.subplots(figsize=(6.5,4));ids=sorted({v['particle'] for v in r})
    for group,size in enumerate(sorted({v['a_cm'] for v in r})):
        identities=sorted({v['particle'] for v in r if v['a_cm']==size})
        for order,identity in enumerate(identities[::max(1,len(identities)//7)]):
            chosen=[v for v in r if v['particle']==identity and v['active']]
            ax.plot([v['time_s'] for v in chosen],[v['x_cm'] for v in chosen],lw=.9,alpha=.8,color=f'C{group}',linestyle=['-','--',':'][group],label=f'a={size:g} см' if order==0 else None)
    ax.set(xlabel='Время [с]',ylabel='Декартова координата x [см]');ax.legend(fontsize=8);ax.grid(alpha=.2);save(fig,'ensemble',p)
    p=EXAMPLES/'dust_ionization/diagnostics.csv';r=rows(p);fig,ax=plt.subplots(figsize=(6.5,4));time=[v['time_s'] for v in r]
    ax.plot(time,[v['B_rms_G'] for v in r],label='Обновляемая химия');ax.plot(time,[v['B_fixed_rms_G'] for v in r],'--',label='Замороженная химия');ax.set(xlabel='Время [с]',ylabel='RMS магнитного поля [G]');ax.legend();ax.grid(alpha=.2);save(fig,'feedback',p)
    p=DATA/'settling_convergence.csv';r=rows(p);space=[v for v in r if v['study']=='space'];fig,ax=plt.subplots(figsize=(6.5,4))
    ax.loglog([1/v['cells'] for v in space],[abs(v['fv']/v['exact']-1) for v in space],'o-',label='Конечные объёмы / квадратура');ax.set(xlabel='1 / число ячеек',ylabel='Относительная ошибка Hd');ax.legend(fontsize=8);ax.grid(alpha=.2);save(fig,'settling_convergence',p)
    p=DATA/'transport_convergence.csv';r=rows(p);fig,axes=plt.subplots(1,2,figsize=(8,3.5))
    for study,ax in zip(['space','time'],axes):
        chosen=[v for v in r if v['study']==study];ax.loglog([1/v['cells'] if study=='space' else v['dt'] for v in chosen],[v['error'] for v in chosen],'o-');ax.set(xlabel='1 / число ячеек' if study=='space' else 'Шаг [с]',ylabel='Ошибка положения [см]',title='Сетка' if study=='space' else 'Время');ax.grid(alpha=.2)
    fig.tight_layout();save(fig,'transport_convergence',p)
    p=DATA/'coagulation_convergence.csv';r=rows(p);fig,ax=plt.subplots(figsize=(6.5,4))
    for q in [2.,1.5,1.25,1.125]:
        chosen=[v for v in r if v['q']==q and v['step_fraction']==.005 and v['speed_cms']==10];base=next(v['mean_mass'] for v in chosen if v['magnetic_fraction']==0);mag=next(v['mean_mass'] for v in chosen if v['magnetic_fraction']==.1);ax.plot(q,mag/base,'o',color='C0')
    ax.plot([],[],'o',color='C0',label='Доля шага 0.005; v=10 см/с');ax.legend(fontsize=8);ax.set(xlabel='Отношение соседних массовых узлов',ylabel='Отношение средних масс f=0.1 / f=0');ax.grid(alpha=.2);save(fig,'coagulation_convergence',p)
    p=DATA/'feedback_convergence.csv';r=rows(p);fig,ax=plt.subplots(figsize=(6.5,4));ax.plot([v['outputs'] for v in r],[v['B_rms_G'] for v in r],'o-',label='Обновляемая химия');ax.plot([v['outputs'] for v in r],[v['B_fixed_rms_G'] for v in r],'s--',label='Замороженная химия');ax.set(xlabel='Число интервалов обновления',ylabel='Конечное RMS B [G]');ax.legend();ax.grid(alpha=.2);save(fig,'feedback_convergence',p)
    (FIG/'provenance.json').write_text(json.dumps(provenance,indent=2,ensure_ascii=False)+'\n')

if __name__=='__main__':main()
