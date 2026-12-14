#!/usr/bin/env python3
###
#AUTHORS: RAZVAN CARACAS
###
"""The figure of the pyrolite melt of the MAGMATOMIX/UMD paper, from the outputs of umd_workflow.py on the example run :
(a) pair distribution functions, (b) mean square displacements, (c) vibrational densities of states, (d) viscosity.

    python3 figure_pyrolite.py [<folder>] [<figure>]

<folder> : where umd_workflow.py ran on pyrolite.a13.T3000K.umd.dat (README.md of this folder). Default : the current folder.
<figure> : the file to write, .pdf or .png. Default : pyrolite.pdf in the current folder.
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASES = ('pyrolite.a13.T3000K','pyrolite.a13.T3000K.outcar')       # the example run, and its name in the validation suite
NEEDED = ('.gofr.dat','.maximum_bonds.inp','.msd.dat','.diffusion.dat','.vibr.err.dat','.visc.dat')
# one color per element, fixed order (categorical palette, light mode), the same in every panel
ELEMENTS = ['Si','Al','Mg','Fe','Ca','Na','O']
COLOURS = dict(zip(ELEMENTS,['#2a78d6','#eb6834','#1baf7a','#eda100','#e87ba4','#008300','#6250d6']))
INK, MUTED, GRID = '#0b0b0b', '#52514e', '#d9d8d4'

def table(path):
    """Column names and values of a tab-separated output, skipping the '#' lines."""
    with open(path) as f:
        lines = [l for l in f if not l.startswith('#')]
    names = lines[0].split()
    return names, np.loadtxt(lines[1:],ndmin=2)

def cutoffs(path,adjacent='O'):
    out = {}
    for line in open(path):
        w = line.split()
        if len(w) == 3 and w[1] == adjacent:
            out[w[0]] = float(w[2])
    return out

def style(ax,xlabel,ylabel,tag):
    for s in ('top','right'):
        ax.spines[s].set_visible(False)
    for s in ('left','bottom'):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=MUTED,labelcolor=INK,labelsize=8)
    ax.grid(True,color=GRID,linewidth=0.5)
    ax.set_axisbelow(True)
    ax.set_xlabel(xlabel,fontsize=9,color=INK)
    ax.set_ylabel(ylabel,fontsize=9,color=INK)
    ax.text(-0.16,1.02,tag,transform=ax.transAxes,fontsize=10,fontweight='bold',color=INK)

def main(folder,out):
    found = [b for b in BASES if os.path.isfile(os.path.join(folder,b+NEEDED[0]))]
    if not found:
        sys.exit('No '+BASES[0]+NEEDED[0]+' in '+folder+' : run first umd_workflow.py -f '+BASES[0]+'.umd.dat there (-h for the usage of this script)')
    p = lambda ext: os.path.join(folder,found[0]+ext)
    missing = [p(ext) for ext in NEEDED if not os.path.isfile(p(ext))]
    if missing:
        sys.exit('Missing : '+', '.join(missing)+' ; umd_workflow.py writes them all')
    fig, axes = plt.subplots(2,2,figsize=(7.0,5.6))
    fig.subplots_adjust(left=0.09,right=0.98,top=0.90,bottom=0.09,wspace=0.32,hspace=0.38)

    # (a) g(r) of the cation-O pairs, with the first minimum (bond cutoff) of each
    names, g = table(p('.gofr.dat'))
    cut = cutoffs(p('.maximum_bonds.inp'))
    ax = axes[0,0]
    for el in ELEMENTS[:-1]:
        y = g[:,names.index(el+'-O')]
        ax.plot(g[:,0],y,color=COLOURS[el],linewidth=1.2)
        ax.plot([cut[el]],[np.interp(cut[el],g[:,0],y)],'o',ms=4,color=COLOURS[el],mec='white',mew=0.8)
    ax.set_xlim(1.0,5.0)
    ax.set_ylim(bottom=0)
    style(ax,'r (Å)','g(r), cation–O','a')

    # (b) mean square displacements, log-log, with the start of each fit (end of the ballistic regime)
    names, msd = table(p('.msd.dat'))
    start = {}
    for line in open(p('.diffusion.dat')):
        w = line.split()
        if w and w[0] == 'column':
            col = w.index('fit_start_(fs)')
        elif w and w[0] in ELEMENTS:
            start[w[0]] = float(w[col])
    ax = axes[0,1]
    t = msd[1:,0]
    for el in ELEMENTS:
        y = msd[1:,names.index(el)]
        ax.plot(t,y,color=COLOURS[el],linewidth=1.2)
        ax.plot([start[el]],[np.interp(start[el],t,y)],'o',ms=4,color=COLOURS[el],mec='white',mew=0.8)
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlim(1,t[-1])
    style(ax,'time (fs)','MSD (Å$^2$)','b')

    # (c) vibrational densities of states with their error band
    names, vd = table(p('.vibr.err.dat'))
    ax = axes[1,0]
    nu = vd[:,0]
    for el in ELEMENTS:
        y = vd[:,names.index('VDos_'+el)]
        e = vd[:,names.index('VDos_'+el+'_err')]
        ax.fill_between(nu,y-e,y+e,color=COLOURS[el],alpha=0.25,linewidth=0)
        ax.plot(nu,y,color=COLOURS[el],linewidth=1.0)
    ax.set_xlim(0,1500)
    ax.set_ylim(bottom=0)
    style(ax,'frequency (cm$^{-1}$)','vDOS (states/cm$^{-1}$)','c')

    # (d) running Green-Kubo viscosity with its error from the blocks
    names, vi = table(p('.visc.dat'))
    ax = axes[1,1]
    t = vi[:,0]
    eta = vi[:,names.index('eta')]*1e3
    err = vi[:,names.index('eta_err')]*1e3
    ax.fill_between(t,eta-err,eta+err,color=MUTED,alpha=0.25,linewidth=0)
    ax.plot(t,eta,color=INK,linewidth=1.2)
    ax.set_xlim(0,t[-1])
    ax.set_ylim(bottom=0)
    style(ax,'time (fs)','η (mPa s)','d')
    ax.annotate('%.1f ± %.1f mPa s' % (eta[-1],err[-1]),xy=(t[-1],eta[-1]),xytext=(-6,12),
                textcoords='offset points',ha='right',fontsize=8,color=INK)

    handles = [matplotlib.lines.Line2D([],[],color=COLOURS[el],linewidth=2) for el in ELEMENTS]
    fig.legend(handles,ELEMENTS,loc='upper center',ncol=7,frameon=False,fontsize=9,
               bbox_to_anchor=(0.5,0.995),handlelength=1.6,columnspacing=1.4)
    fig.savefig(out,dpi=200)
    print('written',out)

if __name__ == '__main__':
    if len(sys.argv) > 3 or any(a.startswith('-') for a in sys.argv[1:]):
        sys.exit(__doc__)
    main(sys.argv[1] if len(sys.argv) > 1 else '.',sys.argv[2] if len(sys.argv) > 2 else 'pyrolite.pdf')
