#!/usr/bin/env python3
###
#AUTHORS: ANAIS KOBSCH
###



"""     ********* Importation of the packages and modules used here *********     """
import sys
import getopt
import glob
import os
import numpy as np
from scipy import stats


def read_columns(msdfile):
    """returns the number of lines before the data and the list of column names (without the time column)"""
    with open(msdfile, 'r') as f:
        nskip = 0
        for line in f:
            nskip += 1
            if not line.startswith('#'):
                return nskip, line.split()[1:]
    return nskip, []


def is_cluster_file(columns):
    """msd_clusters_umd.py files have one column per cluster instance, cl0 cl1 ..., then their mean"""
    return len(columns) > 0 and columns[-1] == 'mean' and columns[0] == 'cl0'


def fit_end(t,tmax=None):
    """end of the fit window: tmax if given, 0.75 of the last time otherwise (the long-time MSD is noisy)"""
    return 0.75*t[-1] if tmax is None else tmax


def calculation_diffusivities(t,data,tmin,dimension=3,tmax=None):
    """     ********* Calculation of the self diffusivities (using linear regression between tmin and tmax) *********     """
    window = (t >= tmin) & (t <= fit_end(t,tmax))
    NewTemps = t[window]
    NewData = data[window]
    #least squared linear regression giving the correlation coefficient
    slope, intercept, r_value, p_value, std_err = stats.linregress(NewTemps, NewData) #intercept = y(x=0), std_err = error on the slope
    R_squared = r_value**2
    #MSD = 2 * dimension * D * t ; A^2/fs -> m^2/s is 10^-5
    diffusivity = slope * 10**(-5) / (2.*dimension)
    diff_err = std_err * 10**(-5) / (2.*dimension)
    return diffusivity , diff_err , R_squared , slope , intercept


def diffusion_exponent(t,data,tmin,tmax):
    """exponent alpha of MSD ~ t^alpha over the fit window (slope in log-log scale), for the cluster MSDs of analyze_msd_clusters.py
    alpha = 1 for normal diffusion ; alpha < 1 means the window is still in the sub-diffusive (caged) regime, alpha > 1 in the ballistic one"""
    window = (t >= tmin) & (t <= tmax) & (t > 0) & (data > 0)
    if np.sum(window) < 3:
        return float('nan')
    return stats.linregress(np.log(t[window]), np.log(data[window]))[0]


def linear_exponent(t,data,tmin,tmax):
    """exponent alpha of MSD - c ~ t^alpha over the fit window (slope in log-log scale), c the intercept of the linear fit over the window,
    for the MSDs of the elements (msd_umd.py, analyze_msd.py) : the cage of the neighbours adds a constant c of 1-2 A^2 to the MSD of a melt,
    so that the MSD itself grows as t^0.5-0.9 in a window where it is linear. alpha = 1 for normal diffusion ; alpha < 1 means the MSD
    still curves down over the window (the cage has not relaxed), alpha > 1 that it curves up (ballistic). For a window that starts
    near t = 0 use diffusion_exponent : there c would be the negative intercept of the ballistic regime"""
    window = (t >= tmin) & (t <= tmax) & (t > 0)
    if np.sum(window) < 3:
        return float('nan')
    y = data[window] - stats.linregress(t[window], data[window])[1]
    ok = y > 0
    if np.sum(ok) < 3:
        return float('nan')
    return stats.linregress(np.log(t[window][ok]), np.log(y[ok]))[0]


def cage_warning(slope,intercept,tmin,tmax):
    """warning when the MSD grows less over the fit window than its offset, the intercept of the fit (the extent of the cage of the
    neighbours) : the atoms do not leave their cage over the run (a solid ; 15-90 % of the offset in glycine, corundum, ZnS at 1000 K,
    1.2-9 times in silicate melts at 3000 K), and D is not significant"""
    if intercept > 0 and slope*(tmax-tmin) < intercept:
        return 'the MSD grows less over the fit window (%.3g A^2) than its offset (%.3g A^2, the cage) : the atoms stay in their cage over the run, D is not significant' % (slope*(tmax-tmin), intercept)
    return ''


BALLISTIC_ALPHA = 1.2     #the ballistic regime (MSD ~ t^2) ends when the local exponent of the MSD falls below this
USABLE = 0.75             #the fits use the lags up to 0.75 of the last one of the MSD (the last ones have few independent time origins)
LATE_FACTOR = 4.0         #the late window, reference of the slope of the MSD : the last factor 4 of the usable lags
CAGE_EXCESS = 0.10        #the cage has relaxed once the slope over [t, 2t] exceeds the late slope by less than 10 %
END_FACTOR = 4.0          #the fit ends at 4 times its start


def usable_end(t):
    """latest end of a fit window : 0.75 of the last time of the MSD, i.e. 37.5 % of the run"""
    return USABLE*t[-1]


def minimum_end(t):
    """earliest default end of a fit window : 0.15 of the last time of the MSD, i.e. 7.5 % of the run (the default end up to 3.5.6)"""
    return 0.15*t[-1]


def cage_end(t,data,tstart):
    """end of the cage regime, from which the MSD is linear : after the ballistic regime the atoms still rattle in the cage of their
    neighbours, which adds 1-2 A^2 to the MSD over 0.3-2 ps in silicate melts at 3000 K, and the slope of the MSD comes down to 6 D from
    above. The slope over [s, 2s], for s from tstart up by factors of 1.1, is compared with the late slope, fitted over the last factor
    LATE_FACTOR of the usable lags ; the cage has relaxed at 2s after the last s at which the slope exceeds the late slope by more than
    CAGE_EXCESS. Returns (start, resolved) : (start of the late window, False) when the excess lasts up to the late window (the run is too
    short for the linear regime) ; (tstart, None) when the MSD is too short for the comparison"""
    tlate = usable_end(t)/LATE_FACTOR
    late = (t >= tlate) & (t <= usable_end(t))
    s = max(tstart, float(np.min(t[t > 0]))) if np.any(t > 0) else tstart
    if np.sum(late) < 3 or 2*s > tlate:
        return tstart, None
    slope_late = stats.linregress(t[late], data[late])[0]
    start, excess = tstart, False
    while 2*s <= tlate:
        window = (t >= s) & (t <= 2*s)
        if np.sum(window) >= 3:
            excess = stats.linregress(t[window], data[window])[0] > (1.0+CAGE_EXCESS)*slope_late
            if excess:
                start = 2*s
        s *= 1.1
    if excess:                                      #still above the late slope at the last comparison
        return float(tlate), False
    return float(start), True


def default_window(t,data,tmin=None,tmax=None):
    """fit window of an MSD : from the end of the cage regime (cage_end, after the end of the ballistic regime) to END_FACTOR times its
    start, at least minimum_end and at most usable_end ; tmin, tmax not None (set by hand) replace the start, the end. data : the
    total MSD of the element, whose window its axes take too. Returns (tmin, tmax, note) ; note : '' or what the user should know"""
    note = ''
    if tmin is None:
        tb = ballistic_end(t,data)
        if tb is None:
            tb = float(t[0])
            note = 'the local exponent of the MSD stays above %g (ballistic) : fitted from the start of the MSD' % BALLISTIC_ALPHA
        tmin, resolved = cage_end(t,data,tb)
        if resolved is None:
            note = 'the MSD is too short to find the end of the cage regime : fitted from the end of the ballistic regime, D is not reliable'
        elif not resolved:
            note = ('the slope of the MSD still comes down at %.0f fs : the run is too short for the linear regime ; D from the late window, '
                    '%.0f - %.0f fs, is an upper bound' % (tmin, tmin, usable_end(t)))
        if tmax is not None and np.sum((t >= tmin) & (t <= tmax)) < 3:
            tmin = tb
            note = 'the end of the fit set by hand comes before the end of the cage regime : fitted from the end of the ballistic regime'
    if tmax is None:
        tmax = min(max(END_FACTOR*tmin, minimum_end(t)), usable_end(t))
        if np.sum((t >= tmin) & (t <= tmax)) < 3:  #a start set by hand near the end of the MSD
            tmax = float(t[-1])
    return float(tmin), float(tmax), note


def ballistic_end(t,data,tmax=None):
    """end of the ballistic regime : the first time at which the local exponent d ln MSD / d ln t, averaged over a factor 1.3 in time,
    falls below BALLISTIC_ALPHA (2 for free flight, 1 for diffusion, < 1 in the cage of the neighbours) ; None if it does not, or if
    the window up to tmax would then have fewer than 3 points"""
    ok = (t > 0) & (data > 0)
    lt, lm = np.log(t[ok]), np.log(data[ok])
    if len(lt) < 3:
        return None
    a = np.gradient(lm, lt)
    cumul = np.concatenate(([0.0], np.cumsum(a)))
    lo, hi = np.searchsorted(lt, lt-0.13), np.searchsorted(lt, lt+0.13, side='right')
    below = np.where((cumul[hi]-cumul[lo])/(hi-lo) < BALLISTIC_ALPHA)[0]
    if len(below) == 0:
        return None
    tb = float(t[ok][below[0]])
    if tmax is not None and np.sum((t >= tb) & (t <= tmax)) < 3:
        return None
    return tb


def regime_warning(alpha):
    """warning when the fit window is not in the diffusive regime, MSD ~ t^alpha with alpha = 1"""
    if alpha < 0.9:
        return ' < 0.9 : the fit window is still sub-diffusive (caged) ; consider a later window -s, -e (-b, -e in msd_umd.py), or a longer run'
    if alpha > 1.1:
        return ' > 1.1 : the fit window is still ballistic ; consider a later start -s (or -b in msd_umd.py) and end -e of the fit'
    return ''


def read_blocks(blockfile):
    """returns the times and a dictionary column name -> list of the MSDs of each block, from a <base>.msd.blocks.dat file"""
    nskip, names = read_columns(blockfile)
    alldata = np.loadtxt(blockfile,skiprows=nskip,ndmin=2)
    blocks = {}
    for icol, name in enumerate(names):
        blocks.setdefault(name.split('#')[0],[]).append(alldata[:,icol+1])    #columns are named El#1, El#2 ...
    return alldata[:,0], blocks


def valid_blocks(t,blocks):
    """the times and the block MSDs of an element over the lags of its blocks : the blocks file has nan beyond them when the elements
    have blocks of different lengths (msd_umd.py since 3.5.7)"""
    if len(blocks) == 0:
        return t, blocks
    valid = np.all(np.isfinite(np.array(blocks)),axis=0)
    return t[valid], [b[valid] for b in blocks]


def block_diffusivity_error(t,blocks,tmin,tmax,dimension=3):
    """error on the D fitted between tmin and tmax on the full trajectory, from the spread of the D fitted on each block of it
    the block MSDs are shorter, so their fit window ends at most at 0.75 of their last time, tend
    the variance of a fitted D grows with the end of the fit window and decreases with the length of the trajectory, so that
    error = stdev(D_blocks) * sqrt(tmax / (nblocks * tend)) ; it is stdev(D_blocks)/sqrt(nblocks) when both windows are the same"""
    t, blocks = valid_blocks(t,blocks)
    tend = min(fit_end(t), tmax) if len(t) > 0 else tmax
    if len(blocks) < 2 or np.sum((t >= tmin) & (t <= tend)) < 3:
        return float('nan')
    D = [calculation_diffusivities(t,data,tmin,dimension,tend)[0] for data in blocks]
    return np.std(D,ddof=1)*np.sqrt(tmax/(len(D)*tend))


def fit_msd(fit,tmin,tmax):
    """fits the MSD of fit (keys t, msd, dimension, blocktimes, blocks) between tmin and tmax : sets tmin, tmax, D, D_err, R2, slope,
    intercept, alpha ; False when the window has fewer than 3 points"""
    t, data = fit['t'], fit['msd']
    if np.sum((t >= tmin) & (t <= tmax)) < 3:
        return False
    D, D_err, R2, slope, intercept = calculation_diffusivities(t,data,tmin,fit['dimension'],tmax)
    note = ''
    if fit['blocks'] is not None:
        D_err = block_diffusivity_error(fit['blocktimes'],fit['blocks'],tmin,tmax,fit['dimension'])
        if np.isnan(D_err):#the error of the linear fit would be much too small : none rather than a wrong one
            note = ('no error : the window must start before the end of the block fits, %.0f fs ; msd_umd.py with this window (-b, -e) makes longer blocks'
                    % fit_end(valid_blocks(fit['blocktimes'],fit['blocks'])[0]))
    cage = cage_warning(slope,intercept,tmin,tmax)
    fit.update(tmin=tmin, tmax=tmax, D=D, D_err=D_err, R2=R2, slope=slope, intercept=intercept, alpha=linear_exponent(t,data,tmin,tmax),
               note=' ; '.join(n for n in (note,cage) if n != ''), cage=cage)
    return True


def plot_fits(fits,refit=None):
    """Plots one MSD at a time with its linear fit and the fit window, one pass with Previous/Next (Next reads Done on the last one and closes the window).
    Each fit is a dictionary with the keys title, t, msd, tmin, tmax, slope, intercept, D, D_err, R2, alpha, and default (the window of -s/-e).
    With refit(fit,tmin,tmax) (True if fitted), two clicks set the window : the first one its start, the second one its end ; Automatic
    goes back to the default window. The fits are changed in place, the caller writes them after the window is closed."""
    import matplotlib.pyplot as plt                     #imported here, so that msd_umd.py, which imports this module, does not need it
    from matplotlib.widgets import Button
    fig, ax = plt.subplots(figsize=(9,6))
    fig.subplots_adjust(bottom=0.2)
    line, = ax.plot([], [], label='MSD')
    fitline, = ax.plot([], [], 'r--', label='linear fit')
    ax.set_xlabel('time (fs)')
    ax.set_ylabel('MSD (A$^2$)')
    ax.legend(loc='upper left')
    state = {'ifit':0, 'span':None, 'clicks':[], 'marks':[], 'message':''}
    def draw():
        fit = fits[state['ifit']]
        line.set_data(fit['t'], fit['msd'])
        tfit = fit['t'][(fit['t'] >= fit['tmin']) & (fit['t'] <= fit['tmax'])]      #the fit is drawn over its window only, so it does not set the scale
        fitline.set_data(tfit, fit['slope']*tfit + fit['intercept'])
        if state['span'] is not None:
            state['span'].remove()
        state['span'] = ax.axvspan(fit['tmin'], fit['tmax'], color='0.9', zorder=0)    #fit window
        for mark in state['marks']:
            mark.remove()
        state['marks'] = [ax.axvline(x, color='tab:green', linewidth=1) for x in state['clicks']]#start clicked, waiting for the end
        ax.set_title(fit['title'] + '  (' + str(state['ifit']+1) + '/' + str(len(fits)) + ')\nfit %.0f - %.0f fs%s :  D = ' % (fit['tmin'],fit['tmax'],
                     '  (set by hand)' if (fit['tmin'],fit['tmax']) != fit['default'] else '') + '%.3e' % fit['D'] + ' +/- ' + '%.2e' % fit['D_err']
                     + ' m$^2$/s,  R$^2$ = ' + '%.3f' % fit['R2'] + ',  alpha = ' + '%.2f' % fit['alpha']
                     + (('\n'+fit['note']) if fit.get('note') else ''), fontsize='medium')
        if refit is not None:
            todo = 'click the end of the fit window' if state['clicks'] else 'click the start of the fit window, then its end'
        else:
            todo = ''
        if state['ifit'] == len(fits)-1:
            todo += '    (last : Done closes'+(' and writes the files)' if refit is not None else ')')
        buttons[-1].label.set_text('Done' if state['ifit'] == len(fits)-1 else 'Next')#Next reads Done on the last fit
        fig.suptitle(todo + (('    '+state['message']) if state['message'] else ''), x=0.98, ha='right', fontsize='small')
        ax.relim()
        ax.autoscale(enable=True)      #re-enabled in case the toolbar zoom switched it off
        fig.canvas.draw_idle()
    def step(delta):
        if state['ifit'] + delta >= len(fits):
            plt.close(fig)
            return
        state['ifit'] = max(0, state['ifit'] + delta)
        state['clicks'], state['message'] = [], ''
        draw()
    def onclick(event):
        if refit is None or event.inaxes is not ax or event.button != 1 or (fig.canvas.toolbar is not None and fig.canvas.toolbar.mode != ''):
            return
        state['message'] = ''
        if not state['clicks']:
            state['clicks'] = [event.xdata]
        else:
            tmin, tmax = sorted((state['clicks'][0], event.xdata))
            state['clicks'] = []
            if not refit(fits[state['ifit']], tmin, tmax):
                state['message'] = 'fewer than 3 points in the window : click both ends again'
        draw()
    def automatic(event):
        state['clicks'], state['message'] = [], ''
        if not refit(fits[state['ifit']], *fits[state['ifit']]['default']):
            state['message'] = 'fewer than 3 points in the default window'
        draw()
    buttons = []
    for label, pos, func in ((('Automatic', 0.43, automatic),) if refit is not None else ()) + (('Previous', 0.59, lambda event: step(-1)),
                                                                                             ('Next', 0.75, lambda event: step(1))):
        bt = Button(fig.add_axes([pos, 0.03, 0.15, 0.06]), label)
        bt.on_clicked(func)
        buttons.append(bt)
    fig._umd_buttons = buttons       #keeps the buttons alive, otherwise they are garbage-collected and stop responding
    fig.canvas.mpl_connect('button_press_event', onclick)
    draw()
    plt.show()


def headerfile(atoms, dirpath, headfile):
    """creation of the newfile with correct header"""
    firstline = ['atom','fit','fit','fit']
    secondline = ['file','fit_start(fs)','fit_end(fs)','error']
    for atom in atoms:
        for i in range(0,8):
            firstline.append(atom)
        secondline.extend(['D(m2/s)','D_stdev','R_squared','slope','intercept','alpha','fit_start(fs)','fit_end(fs)'])
    newfilename = dirpath+'/diffusivities.txt'
    print('The file ',newfilename,' is created')
    f = open(newfilename,'w')
    if headfile != '':
        with open(headfile,'r') as hf:
            for line in hf:
                f.write(line)
    f.write("\t".join(x for x in firstline)+ "\n")
    f.write("\t".join(x for x in secondline)+ "\n")
    return f



def main(argv):
    """     ********* Main program *********     """
    SkipTemps = None                                                                #None : the end of the cage regime of each column
    EndTemps = None                                                                 #None : 4 times the start, 7.5 - 37.5 % of the run
    headfile = ''
    plot = False
    try:
        options,arg = getopt.getopt(argv,"hs:e:f:v",["sSkipTemps","eEndTemps","file","visual"])
    except getopt.GetoptError:
        print('analyze_msd.py -s <SkipTemps>(time in fs, default : end of the cage regime) -e <EndTemps>(time in fs, default see -h) -f <header file (default none)> -v')
        sys.exit()
    for opt,arg in options:
        if opt == '-h':
            print('analyze_msd.py program to compute self diffusivities from the msd.dat files of msd_umd.py and write them in a diffusivities.txt file per subfolder')
            print('analyze_msd.py -s <SkipTemps>(time in fs, default : end of the cage regime) -e <EndTemps>(time in fs, default see below) -f <header file (default none)> -v')
            print('The MSD is fitted linearly between SkipTemps and EndTemps (the same windows as msd_umd.py). Both can be set by hand, here or with -v.')
            print('Default SkipTemps : the end of the cage regime of each column. After the ballistic regime (local exponent d ln MSD / d ln t,')
            print('averaged over a factor 1.3 in time, above '+str(BALLISTIC_ALPHA)+') the atoms still rattle in the cage of their neighbours, which adds 1-2 A^2')
            print('to the MSD of a melt over 0.3-2 ps : its slope comes down to 6 D from above, and a fit there overestimates D (by 10-120 %')
            print('in silicate melts at 3000 K, up to 3 times for minor elements). The slope over [t, 2t] is compared with the late slope, fitted')
            print('over the last factor '+str(int(LATE_FACTOR))+' of the usable lags (9.4 - 37.5 % of the run) ; the fit starts at 2t after the last t at which')
            print('it exceeds the late slope by more than '+str(int(100*CAGE_EXCESS))+' %. If it still does at the late window, the run is too short for the')
            print('linear regime : the fit takes the late window, and D is an upper bound (a warning says so). The axes El_x ... take the window')
            print('of the total MSD El.')
            print('Default EndTemps : '+str(int(END_FACTOR))+' times SkipTemps, at least 0.15 and at most 0.75 of the last time of the MSD (7.5 - 37.5 % of the run).')
            print('-v : display each MSD with its linear fit and the fit window (grey), one at a time (default: no display). Two clicks on the')
            print('     graph set the fit window of this MSD : the first one its start, the second one its end ; D, its error, R^2 and alpha')
            print('     are fitted again at once. Automatic : back to the default window. Previous/Next : the other MSDs, one pass ; Next reads')
            print('     Done on the last one and closes the window (so does closing it), and the diffusivities.txt files are then written with the')
            print('     windows set. Clicks are ignored while the zoom or pan of the toolbar is active.')
            print('Cluster MSD files from msd_clusters_umd.py are skipped : use analyze_msd_clusters.py for them.')
            print('')
            print('headerfile is a txt file containing the element and number (useful to compute the densities)')
            print('')
            print('This code produces a diffusivities.txt file with:')
            print('     - a column with filename, then the start and end of the fit of -s/-e (fs ; \'automatic\' : the default window of each')
            print('       column), and the origin of the error (blocks or fit)')
            print('     - 8 columns per atom type (all the columns found in the files of the folder ; nan if a file does not have it)')
            print('         - Diffusivity (m^2/s), D = slope/6 for the total MSD and slope/2 for the MSD along one axis (columns El_x, El_a, ...)')
            print('         - stdev on diffusivity (m^2/s): if <base>.msd.blocks.dat (written by msd_umd.py) exists, the standard error')
            print('           from the D fitted on each block of the trajectory, stdev(D_blocks)*sqrt(EndTemps/(nblocks*end of the block fit)),')
            print('           i.e. stdev(D_blocks)/sqrt(nblocks) when the block and full fits share the same window ; otherwise the standard')
            print('           error of the slope of the fit, which underestimates the uncertainty as the MSD points are correlated. A window')
            print('           starting after the end of the block fits has no error (nan) : msd_umd.py with this window (-b, -e) adapts its blocks')
            print('         - R^2  coefficient associated to the fit')
            print('         - slope of the fit')
            print('         - intercept (y(x=0))')
            print('         - alpha, exponent of MSD - c ~ t^alpha over the fit window, c the intercept of the fit (the offset of the cage) : 1 for')
            print('           normal diffusion, < 1 if the MSD still curves down (cage), > 1 if it curves up (ballistic) ; a warning outside 0.9-1.1')
            print('         - start and end of the fit window of this column (fs) : those of -s/-e (by default its own window, see above),')
            print('           or those set by clicks with -v')
            sys.exit()
        elif opt in ("-s","--sSkipTemps"):
            SkipTemps = float(arg)
        elif opt in ("-e","--eEndTemps"):
            EndTemps = float(arg)
        elif opt in ('-f','--file'):
            headfile = str(arg)
        elif opt in ('-v','--visual'):
            plot = True
    folders = []                                                                    #(folder, its columns, its files : (file, window, error, fits))
    for dirpath, dirnames, filenames in os.walk(os.curdir):
        files = []
        atoms = []                                                                  #all the columns found in the files of the folder, in order of appearance
        for file in sorted(glob.glob(dirpath+'/*.msd.dat')):                       #I list every msd files in alphabetic order
            nskip, columns = read_columns(file)
            if is_cluster_file(columns):
                print(file,': cluster MSD, skipped (use analyze_msd_clusters.py)')
                continue
            files.append(file)
            atoms += [atom for atom in columns if atom not in atoms]
        if files == []:
            continue
        rows = []
        for file in files:
            nskip, columns = read_columns(file)
            alldata = np.loadtxt(file,skiprows=nskip,ndmin=2)
            Temps = alldata[:,0]
            blockfile = file[:-len('.msd.dat')]+'.msd.blocks.dat'
            if os.path.isfile(blockfile):
                BlockTemps, blocks = read_blocks(blockfile)
                error = 'blocks'
            else:
                BlockTemps, blocks = None, {}
                error = 'fit'
            print(file,': fit from ',('the end of the cage regime of each column' if SkipTemps is None else SkipTemps),' to ',
                  ('4 times its start (7.5 - 37.5 % of the run)' if EndTemps is None else EndTemps),
                  ' fs ; errors on D from the '+('blocks in '+blockfile if error=='blocks' else 'linear fit'))
            fits = {}
            for atom in columns:
                data = alldata[:,columns.index(atom)+1]
                total = atom.split('_')[0]                  #the window of the total MSD of the element, also for its axes (El_x ...)
                tmin, tmax, note = default_window(Temps,alldata[:,columns.index(total)+1] if total in columns else data,SkipTemps,EndTemps)
                if note != '' and (atom == total or total not in columns):
                    print('   ',atom,':',note)
                fit = {'title':file+' : '+atom, 't':Temps, 'msd':data, 'default':(tmin,tmax),
                       'dimension':1 if '_' in atom else 3,                 #El_x, El_a, El_1 ... are MSDs projected along one axis
                       'blocktimes':BlockTemps, 'blocks':blocks.get(atom)}
                if not fit_msd(fit,tmin,tmax):
                    print('   ',atom,': fewer than 3 points between ',tmin,' and ',tmax,' fs')
                    continue
                warning = regime_warning(fit['alpha'])
                if warning != '':
                    print('   ',atom,': alpha = ','%.2f' % fit['alpha'],warning)
                if fit['cage'] != '':
                    print('   ',atom,':',fit['cage'])
                fits[atom] = fit
            rows.append((file,(SkipTemps,EndTemps),error,fits))
        folders.append((dirpath,atoms,rows))
    allfits = [fit for dirpath, atoms, rows in folders for file, window, error, fits in rows for fit in fits.values()]
    if plot and allfits != []:
        plot_fits(allfits,fit_msd)
        for fit in allfits:
            if (fit['tmin'],fit['tmax']) != fit['default']:
                print(fit['title'],': window set by hand, ','%.0f' % fit['tmin'],' - ','%.0f' % fit['tmax'],' fs : D = ','%.3e' % fit['D'],' +/- ',
                      '%.2e' % fit['D_err'],' m2/s, R2 = ','%.3f' % fit['R2'],', alpha = ','%.2f' % fit['alpha'],(' ; '+fit['note']) if fit['note'] else '')
    for dirpath, atoms, rows in folders:                                            #written after the plots, with the windows set there
        f = headerfile(atoms, dirpath, headfile)
        for file, window, error, fits in rows:
            results = [file, 'automatic' if window[0] is None else str(window[0]), 'automatic' if window[1] is None else str(window[1]), error]
            for atom in atoms:
                if atom not in fits:
                    results.extend(['nan']*8)
                    continue
                fit = fits[atom]
                results.extend([str(fit[key]) for key in ('D','D_err','R2','slope','intercept','alpha','tmin','tmax')])
            f.write("\t".join(x for x in results)+ "\n")                  #we write in the file the result line
        f.close()


#     ********* Execution *********
if __name__ == "__main__":
    main(sys.argv[1:])
