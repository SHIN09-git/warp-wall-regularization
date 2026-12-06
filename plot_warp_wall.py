#!/usr/bin/env python3
"""Plot the two comparisons from the JSON written by warp_wall_regularization.py."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results', type=Path, default=Path('warp_wall_results.json'))
    p.add_argument('--output', type=Path, default=Path('warp_wall_curves.png'))
    p.add_argument('--geometry', type=Path, default=Path('warp_wall_polar_geometry.png'))
    args = p.parse_args()
    data = json.loads(args.results.read_text(encoding='utf-8'))
    plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans',
                         'axes.spines.right':False,'axes.spines.top':False,'axes.axisbelow':True,
                         'axes.edgecolor':'#7a8484','xtick.color':'#3a4748','ytick.color':'#3a4748'})
    green, rust = '#096764', '#ac4826'
    fig,(a,b) = plt.subplots(1,2,figsize=(8.15,2.77),constrained_layout=True)
    rows = data['summary']
    e = np.array([r['eta'] for r in rows])
    for key, name, color, marker in [('objective_interval',r'$C_\eta$',green,'o'),
                                     ('transverse_interval',r'$T(u_\eta)$',rust,'s')]:
        limits=np.asarray([r[key] for r in rows]).T
        mid=limits.mean(axis=0)
        a.errorbar(e,mid,yerr=np.maximum(0,[mid-limits[0],limits[1]-mid]),color=color,
                   marker=marker,ms=3.5,lw=1.5,capsize=2,label=name,zorder=4)
    a.axhline(data['radial_C0'],color='#858481',ls='--',lw=0.9,label=r'$T_{\rm rad}$')
    a.set_xscale('log'); a.set_xlabel(r'Penalty weight $\eta$'); a.set_ylabel('Dimensionless energy')
    a.set_title('Quadratic penalty',loc='left',fontsize=11,fontweight='semibold')
    a.legend(frameon=False,fontsize=8,loc='upper left',ncol=1)
    valid=[r for r in data['hard_cap'] if 'scaled_upper' in r]
    exponent=np.log10([float(r['M']) for r in valid])
    lower=[r['scaled_lower'] for r in valid]; upper=[r['scaled_upper'] for r in valid]
    if valid:
        b.fill_between(exponent,lower,upper,color='#b4d6d2',alpha=.35)
        b.plot(exponent,upper,'o-',ms=3,lw=1.3,color=green,label='Trial upper bound')
        b.plot(exponent,lower,'s-',ms=3,lw=1.3,color=rust,label='Cap lower bound')
    b.axhline(1,color='#6d7173',lw=1,ls='--',label='Exact limiting value')
    b.set_xticks([1,4,8,16,24,32]);b.set_ylim(0,1.87)
    b.set_xlabel(r'$\log_{10} M$');b.set_ylabel(r'$12 M\,\log M\,[P(M)-C_0]$')
    b.set_title('Pointwise gradient cap',loc='left',fontsize=11,fontweight='semibold')
    b.legend(frameon=False,fontsize=7,loc='lower right')
    for ax in (a,b): ax.grid(axis='y',alpha=.20)
    fig.savefig(args.output,dpi=230,facecolor='white',bbox_inches='tight',pad_inches=.07)
    plt.close(fig)

    # The fixed-s approach meets the inner polar plane away from its axial tip.
    k = data['aspect']
    if k==2:
        fig,ax=plt.subplots(figsize=(6.15,2.14),constrained_layout=True)
        x=np.linspace(0,2,901); s=np.linspace(0,2,701)
        xx,ss=np.meshgrid(x,s)
        core=xx*xx+ss*ss<=1
        ann=(xx<1) & ~core & (xx*xx+ss*ss<4)
        u=np.zeros_like(xx);u[core]=1
        a=np.sqrt(1-xx[ann]**2);b=np.sqrt(4-xx[ann]**2)
        u[ann]=np.log(b/ss[ann])/np.log(b/a)
        ax.pcolormesh(x,s,u,cmap='Blues',vmin=0,vmax=1,shading='auto',rasterized=True)
        theta=np.linspace(0,np.pi/2,321)
        for radius in (1,2):
            ax.plot(radius*np.cos(theta),radius*np.sin(theta),lw=1.1,color='#344c50')
        ax.plot([1,1],[0,np.sqrt(3)],ls='--',lw=1.1,color=rust)
        for fixed_s in (.84,1.25,1.51):
            ax.annotate('',xy=(.99,fixed_s),xytext=(.72,fixed_s),
                        arrowprops=dict(arrowstyle='->',color=rust,lw=1.25))
        ax.plot(1,0,'o',ms=4,color=rust,clip_on=False)
        ax.text(.21,.32,'core',color='white',fontsize=9)
        ax.text(1.045,.76,r'$u_0=0$',color='#354e56')
        ax.text(2.12,1.53,'Fixed transverse radius',color=rust,fontsize=10,weight='bold')
        ax.text(2.12,1.18,'Arrows approach the polar plane',fontsize=9,color='#354e56')
        ax.text(2.12,.91,r'$x=1$ at fixed $s>0$.',fontsize=9,color='#354e56')
        ax.text(2.12,.39,r'Inner radius $1$, outer radius $2$.',fontsize=8,color='#586d70')
        ax.set(xlim=(0,4.65),ylim=(0,2.12),xticks=[0,1,2],yticks=[0,1,2]);ax.set_aspect('equal')
        ax.spines['bottom'].set_bounds(0,2);ax.spines['left'].set_bounds(0,2)
        ax.set_ylabel(r'$s$');ax.text(1.42,-.29,r'$x$',transform=ax.transData)
        fig.savefig(args.geometry,dpi=230,facecolor='white',bbox_inches='tight',pad_inches=.04)
        plt.close(fig)


if __name__=='__main__':
    main()
