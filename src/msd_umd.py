#!/usr/bin/env python3
# -*- coding: utf-8 -*-

### Author : Kevin Jiguet-Covex
### FFT engine and axes decomposition : Razvan Caracas



import sys,getopt,os.path
import umd_processes_fast as umdpf
import time
import ast
import numpy as np
from analyze_msd import calculation_diffusivities, block_diffusivity_error, linear_exponent, cage_warning, regime_warning, fit_end, default_window, BALLISTIC_ALPHA, CAGE_EXCESS, END_FACTOR, LATE_FACTOR

BLOCK_REACH = 1.5          #the fits of the blocks must reach 1.5 times the start of the fit window


def msd_fft(x):#Mean square displacement of each column of x (time along axis 0), averaged over all the time origins
    #Uses the FFT algorithm of Calandrini et al. (nMoldyn) : MSD(m) = S1(m) - 2 S2(m), in O(N log N) instead of O(N^2)
    #Returns MSD(m) for all the lags m = 0 .. len(x)-1
    n = x.shape[0]
    x = x - x.mean(axis=0)#The MSD is invariant to a constant shift ; centring limits the round-off errors on long unwrapped trajectories
    F = np.fft.rfft(x, n=2*n, axis=0)#Zero-padding to 2n gives the non-cyclic autocorrelation
    S2 = np.fft.irfft(F*F.conj(), n=2*n, axis=0)[:n]#S2(m) = sum_k x(k).x(k+m)
    D = x**2
    cs = np.concatenate([np.zeros((1,)+D.shape[1:]), np.cumsum(D, axis=0)])
    lags = np.arange(n)
    S1 = (cs[n] - cs[lags]) + cs[n-lags]#S1(m) = sum_{k=0}^{n-1-m} x(k+m)^2 + x(k)^2
    counts = (n - lags).reshape((-1,)+(1,)*(x.ndim-1))#Number of time origins for each lag
    msd = (S1 - 2.0*S2)/counts
    msd[0] = 0.0#Exactly zero by definition, instead of a round-off residual
    return msd


def msd_atoms(X,lags,U=None,AxesAreCartesian=False,progress=True):#MSD of each atom, total and projected on the unit vectors U
    #X : (nsteps,natom,3) absolute (unwrapped) cartesian coordinates
    #Returns the total MSD (nlags,natom) and the projected MSDs (nlags,natom,nAxes), or None if there are no axes
    nsteps,natom,_ = X.shape
    total = np.zeros((len(lags),natom))
    proj = None if U is None else np.zeros((len(lags),natom,len(U)))
    batch = max(1, 5000000//(3*nsteps))#Atoms are processed in batches, to limit the memory used by the FFTs
    for a0 in range(0,natom,batch):
        if progress:
            sys.stdout.write("\rCalculating MSD. Progress : "+str((100*a0)//natom)+"%")
            sys.stdout.flush()
        Xb = X[:,a0:a0+batch,:]
        cart = msd_fft(Xb)[lags]#MSD along x, y and z ; their sum is the total MSD, for any cell shape
        total[:,a0:a0+batch] = cart.sum(axis=-1)
        if U is not None:
            if AxesAreCartesian:
                proj[:,a0:a0+batch,:] = cart
            else:
                proj[:,a0:a0+batch,:] = msd_fft(Xb @ U.T)[lags]#Projection of the trajectory on each axis, then 1D MSD
    if progress:
        sys.stdout.write("\rCalculating MSD. Progress : 100%\n")
    return total, proj


def msd_elements(total,proj,typat,ntypat):#Mean over the atoms of each element ; MSD[element][0] is the total MSD, MSD[element][1+k] its component along axis k
    nAxes = 0 if proj is None else proj.shape[2]
    MSD = np.zeros((ntypat,1+nAxes,total.shape[0]))
    for itypat in range(ntypat):
        MSD[itypat][0] = total[:,typat==itypat].mean(axis=1)
        for kk in range(nAxes):
            MSD[itypat][1+kk] = proj[:,typat==itypat,kk].mean(axis=1)
    return MSD


TensorAxes = np.array([[1,0,0],[0,1,0],[0,0,1],[1,1,0],[0,1,1],[1,0,1]])/np.linalg.norm([[1,0,0],[0,1,0],[0,0,1],[1,1,0],[0,1,1],[1,0,1]],axis=1)[:,None]
TensorLabels = ['xx','yy','zz','xy','yz','zx']


def tensor_components(proj):#MSDs projected on x, y, z, (x+y)/sqrt2, (y+z)/sqrt2, (z+x)/sqrt2 (last axis) -> components <dx dx>, <dy dy>, <dz dz>, <dx dy>,
    #<dy dz>, <dz dx> of the MSD tensor : <du^2> = (<di^2> + <dj^2>)/2 + <di dj> along u = (i+j)/sqrt2
    T = proj.copy()
    for k,(i,j) in enumerate(((0,1),(1,2),(2,0))):
        T[...,3+k] = proj[...,3+k]-0.5*(proj[...,i]+proj[...,j])
    return T


def tensor(D6):#3x3 symmetric tensor from its components xx, yy, zz, xy, yz, zx
    return np.array([[D6[0],D6[3],D6[5]],[D6[3],D6[1],D6[4]],[D6[5],D6[4],D6[2]]])


def principal(D6):#Principal values (decreasing) and directions (columns) of a tensor given by its 6 components
    w, v = np.linalg.eigh(tensor(D6))
    order = np.argsort(w)[::-1]
    v = v[:,order]
    v *= np.sign(v[np.argmax(np.abs(v),axis=0),np.arange(3)])          #largest component of each direction positive
    return w[order], v


def plane_directions(arg,step=5):#Unit vectors every step degrees in the plane of two vectors (orthonormalized : true angles)
    P = np.array([float(x) for x in ast.literal_eval(arg)]).reshape(2,3)
    a = P[0]/np.linalg.norm(P[0])
    b = P[1]-(P[1] @ a)*a
    if np.linalg.norm(b) < 1e-8:
        print('ERROR : the two vectors of the plane -p are parallel.')
        sys.exit()
    b /= np.linalg.norm(b)
    thetas = np.arange(0,180,step)
    return thetas, np.cos(np.radians(thetas))[:,None]*a+np.sin(np.radians(thetas))[:,None]*b, a, b


def write_tensor(filename,umdfile,elements,Dfull,Dblocks,tmins,tmaxs,tends,plane):#Diffusion tensor of each element, principal values and directions, and D in a plane
    #Dfull[element] : the 6 components (m2/s) ; Dblocks[element] : the 6 components fitted on each block (list), or [] ; tmins, tmaxs : the fit window of
    #each element, tends : the end of its block fits ; errors from the spread over the blocks, scaled as block_diffusivity_error : stdev * sqrt(tmax/(nblocks*tend))
    def err(values,tmax,tend):#values : one row per block
        return np.std(values,axis=0,ddof=1)*np.sqrt(tmax/(len(values)*tend))
    f = open(filename,'w')
    f.write('# Diffusion tensors from '+umdfile+' : <dr_i dr_j> = 2 D_ij t, fit from fit_start to fit_end (of each element) ; D in m2/s ; '
            +('errors from '+str(max(len(B) for B in Dblocks))+' blocks' if max(len(B) for B in Dblocks) > 1 else 'no errors (no blocks)')+'\n')
    f.write('# D along a unit vector n : n.D.n ; isotropic D = trace/3 (= D of the total MSD) ; principal directions : cartesian unit vectors\n')
    for el,D6,B,tmin,tmax,tend in zip(elements,Dfull,Dblocks,tmins,tmaxs,tends):
        B = np.array(B)
        blocks = len(B) > 1
        e6 = err(B,tmax,tend) if blocks else np.full(6,np.nan)
        w, v = principal(D6)
        ew = err([principal(b)[0] for b in B],tmax,tend) if blocks else np.full(3,np.nan)
        iso = np.trace(tensor(D6))/3.0
        eiso = err([np.trace(tensor(b))/3.0 for b in B],tmax,tend) if blocks else np.nan
        f.write('\nelement '+el+'\n')
        f.write('fit_start_(fs)\t'+str(tmin)+'\n')
        f.write('fit_end_(fs)\t'+str(tmax)+'\n')
        f.write('component\tD_(m2/s)\terror\n')
        for lab,d,e in zip(TensorLabels,D6,e6):
            f.write(lab+'\t'+str(d)+'\t'+str(e)+'\n')
        f.write('isotropic\t'+str(iso)+'\t'+str(eiso)+'\n')
        f.write('principal\tD_(m2/s)\terror\tx\ty\tz\n')
        for k in range(3):
            f.write('D'+str(k+1)+'\t'+str(w[k])+'\t'+str(ew[k])+'\t'+'\t'.join('%.6f' % c for c in v[:,k])+'\n')
        f.write('anisotropy D1/D3\t'+str(w[0]/w[2] if w[2] > 0 else float('nan'))+'\n')
        print('{:<4s} D (m2/s) isotropic {:.4e} +/- {:.1e} ; principal {:.4e} {:.4e} {:.4e} (+/- {:.1e} {:.1e} {:.1e})'.format(el,iso,eiso,*w,*ew))
        for k in range(3):
            print('       D'+str(k+1)+' along ['+', '.join('%.3f' % c for c in v[:,k])+']')
    if plane is not None:
        thetas, dirs, a, b = plane
        f.write('\nD along the directions cos(theta) a + sin(theta) b of the plane a = ['+', '.join('%.6f' % c for c in a)+'], b = ['+', '.join('%.6f' % c for c in b)+'] (orthonormalized)\n')
        f.write('theta_(deg)\t'+'\t'.join(el+'\t'+el+'_error' for el in elements)+'\n')
        for th,n in zip(thetas,dirs):
            row = [str(th)]
            for D6,B,tmax,tend in zip(Dfull,Dblocks,tmaxs,tends):
                row.append(str(n @ tensor(D6) @ n))
                row.append(str(err([n @ tensor(bb) @ n for bb in B],tmax,tend)) if len(B) > 1 else 'nan')
            f.write('\t'.join(row)+'\n')
    f.close()
    print('Diffusion tensors printed in file ',filename)


def main(argv):
    vv = 1
    ballistic = 0
    autostart = True            #the fit starts at the end of the cage regime of each element, unless -b is given
    FitEnd = None
    nBlocks = 5
    umdpf.headerumd()
    start=time.time()
    umdfile=''
    Mode = "elements"
    AxesMode = None
    Axes = None
    nCores=None
    planearg = None
    first = 0
    sampling = 1
    try:
        opts, arg = getopt.getopt(argv,"hf:i:s:z:v:b:e:n:m:a:k:p:",["fumdfile","iInitialStep","sSampling","zHorizontalJump","vVerticalJump","bBallistic","eFitEnd","nBlocks","mMode","aAxes","knCores","pPlane"])
    except getopt.GetoptError:
        print ('msd_umd.py -f <UMD_filename> -i <InitialStep> -s <Sampling> -v <VerticalJump> -b <Ballistic> -e <FitEnd> -n <nBlocks> -m <Mode> -a <Axes> -k <nCores>')
        sys.exit(2)
    for opt, arg in opts:
        if opt == '-h':
            print ('Program to compute the Mean Square Displacement. Usage: ')
            print ('msd_umd.py -f <UMD_filename> -i <InitialStep> -s <Sampling> -v <VerticalJump> -b <Ballistic> -e <FitEnd> -n <nBlocks> -m <Mode> -a <Axes> -k <nCores>')
            print ('UMD_filename = input file with the trajectory, in UMD format.')
            print ('-f all : every *.umd.dat file of the current folder, one after the other.')
            print ('-i : InitialStep. number of initial snapshots discarded. Default is 0.')
            print ('-s : Sampling. one snapshot out of s is used (the time step becomes s times longer). Default is 1. The steps of -v, -b, -e')
            print ('     count the snapshots used.')
            print (' The MSD is averaged over all the possible time origins, for time lags up to half the length of the trajectory.')
            print (' It is computed with Fast Fourier Transforms, so no sub-sampling of the time origins is needed.')
            print ('-v : VerticalJump. the MSD is written every VerticalJump time lags. Default is 1.')
            print ('-b : Ballistic. start of the fit, in steps ; the MSD is written and fitted only for time lags >= Ballistic.')
            print ('     Default : the MSD is written from the lag 0, and the fit of each element starts at the end of its cage regime (as')
            print ('     analyze_msd.py). After the ballistic regime (local exponent d ln MSD / d ln t, averaged over a factor 1.3 in time, above '+str(BALLISTIC_ALPHA)+')')
            print ('     the atoms still rattle in the cage of their neighbours, which adds 1-2 A^2 to the MSD of a melt over 0.3-2 ps : its slope')
            print ('     comes down to 6 D from above, and a fit there overestimates D (by 10-120 % in silicate melts at 3000 K, up to 3 times')
            print ('     for minor elements). The slope over [t, 2t] is compared with the late slope, fitted over the last factor '+str(int(LATE_FACTOR))+' of the')
            print ('     usable lags (9.4 - 37.5 % of the run) ; the fit starts at 2t after the last t at which it exceeds the late slope by more')
            print ('     than '+str(int(100*CAGE_EXCESS))+' %. If it still does at the late window, the run is too short for the linear regime : the fit takes the')
            print ('     late window, and D is an upper bound (a warning says so). Its axes and tensor components take the window of the total MSD')
            print ('     of the element.')
            print ('-e : FitEnd. end of the fit, in steps. Default : '+str(int(END_FACTOR))+' times the start, at least 7.5 % and at most 37.5 % of the trajectory')
            print ('     (0.15 and 0.75 of the last lag). The window can also be set by hand afterwards, with analyze_msd.py -s -e or -v.')
            print ('-n : nBlocks. the trajectory is also cut into consecutive blocks ; the spread of the D fitted on each block gives the error')
            print ('     on D, stdev(D_blocks)*sqrt(end of the fit/(number of blocks*end of the block fit)). The fit on the blocks ends at most at')
            print ('     0.75 of their last lag, and must reach '+str(BLOCK_REACH)+' times the start of the fit of the element : nBlocks is the largest number')
            print ('     of blocks, used when they are long enough, otherwise fewer (2 at least ; an error from 2 or 3 blocks is itself uncertain by')
            print ('     50-70 %). The block MSDs are written in <base>.msd.blocks.dat (nan beyond the lags of the shorter blocks), used also by')
            print ('     analyze_msd.py. Default is 5 ; 0 or 1 to switch off.')
            print ("-m : mode. 'elements' (default) to print the mean MSD of each element, or 'atoms' to print the MSD of each individual atom followed by the mean MSD of each element.")
            print ('-a : Axes. decomposition of the MSD along axes. If absent, only the total MSD is computed. Options are:')
            print ('     cart  : along the cartesian axes x, y, z. The three components add up to the total MSD.')
            print ('     cryst : along the crystallographic axes a, b, c of the initial cell (Auto is accepted as a synonym).')
            print ('             For non-orthogonal cells the three components do not add up to the total MSD.')
            print ('     a list of floats [x1,y1,z1,x2,y2,z2,...] describing any number of axes, e.g. -a [1,0,0,0,1,0,0,1,1]')
            print ('             calculates the MSD along the axes [1,0,0], [0,1,0] and [0,1,1].')
            print ('     Each axis component is the MSD of the displacement projected on the unit vector of that axis,')
            print ('     so that the diffusion coefficient along the axis is D = slope / 2 (D = slope / 6 for the total MSD).')
            print ('     tensor : the components xx, yy, zz, xy, yz, zx of the MSD tensor <dr_i dr_j> (from the MSDs along x, y, z and the three')
            print ('             diagonals (i+j)/sqrt2), fitted as 2 D_ij t, and <base>.diffusion.tensor.dat : the diffusion tensor of each element with')
            print ('             its errors, its principal values D1 >= D2 >= D3 and directions, the isotropic D (trace/3) and the anisotropy D1/D3.')
            print ('             D along any unit vector n is n.D.n. Noise makes D1 > D3 even for an isotropic system : compare D1 - D3 with the errors.')
            print ('-p : with -a tensor, D along the directions of a plane, every 5 degrees, given by two vectors [a1,a2,a3,b1,b2,b3] (made orthonormal),')
            print ('     added to <base>.diffusion.tensor.dat (formerly MSDdistrib.py).')
            print ('-k : nCores. number of cores used to read the UMD file. Default is all.')
            print ('Output : <base>.msd.dat, one time column (fs), then one column per element (or per atom and per element)')
            print (' named El for the total MSD, and El_x, El_a, El_1 ... for the components along the axes. MSD in A^2.')
            print (' <base>.diffusion.dat : diffusion coefficient of each element (and along each axis), D = slope/6 for the total MSD')
            print (' and slope/2 along one axis, with its error, the R^2 of the fit, the exponent alpha of MSD - c ~ t^alpha over the fit window')
            print (' (c the intercept of the fit, the offset of the cage ; 1 for normal diffusion, < 1 if the MSD still curves down), and the fit window.')
            print (' For windows set by hand with plots (-v), or many files at once, use analyze_msd.py.')
            sys.exit()
        elif opt in ("-f", "--fumdfile"):
            umdfile = str(arg)
            print ('I will use the ',umdfile,' for input','\n')
        elif opt in ("-i", "--iInitialStep"):
            first = int(arg)
        elif opt in ("-s", "--sSampling"):
            sampling = int(arg)
            if sampling<=0 :
                print('ERROR : sampling -s has to be strictly positive.')
                sys.exit()
        elif opt in ("-z", "--zHorizontalJump"):
            print ('The horizontal jump -z is no longer needed (all the time origins are used) and is ignored.')
        elif opt in ("-v", "--vVerticalJump"):
            vv = int(arg)
            if vv<=0 :
                print('ERROR : vertical jump -v has to be strictly positive.')
                sys.exit()
        elif opt in ("-b", "--bBallistic"):
            ballistic = int(arg)
            autostart = False
            if ballistic<0 :
                print('ERROR : ballistic -b has to be positive or zero.')
                sys.exit()
        elif opt in ("-e", "--eFitEnd"):
            FitEnd = int(arg)
        elif opt in ("-n", "--nBlocks"):
            nBlocks = int(arg)
        elif opt in ("-m","--mMode"):
            Mode=str(arg)
            if Mode not in ("elements","atoms"):
                print("ERROR : mode -m has to be 'elements' or 'atoms'.")
                sys.exit()
        elif opt in ("-a","--aAxes"):
            if arg in ("cart","xyz"):
                AxesMode = "cart"
            elif arg in ("cryst","abc","Auto"):
                AxesMode = "cryst"
            elif arg == "tensor":
                AxesMode = "tensor"
            else :
                AxesMode = "custom"
                try :
                    Axes = [float(x) for x in ast.literal_eval(arg)]
                except (ValueError,SyntaxError,TypeError):
                    print('ERROR : axes -a have to be cart, cryst, or a list of floats such as [1,0,0,0,1,1].')
                    sys.exit()
                if len(Axes)==0 or len(Axes)%3!=0 :
                    print('ERROR : the list of axes -a must contain 3 components per axis.')
                    sys.exit()
        elif opt in ("-k","--nCores"):
            nCores = int(arg)
        elif opt in ("-p","--pPlane"):
            planearg = arg


    umdfile = umdpf.umd_input(umdfile)                     #<run>.umd.dat.gz : decompressed into a temporary file, the outputs named from <run>.umd.dat
    if (os.path.isfile(umdpf.real_path(umdfile))):
        base = umdfile[:-8] if umdfile.endswith('.umd.dat') else os.path.splitext(umdfile)[0]
        umdpf.remove_former_outputs([base+ext for ext in ('.msd.dat','.msd.blocks.dat','.diffusion.dat','.diffusion.tensor.dat')])#of a former run

        MyCrystal,SnapshotsValues,TimeStep,numsteps = umdpf.read_values(umdfile,"absxcart","line",sampling,first,nCores=nCores)
        TimeStep = TimeStep*sampling                                            #time between two snapshots used
        X = np.array(SnapshotsValues).reshape(len(SnapshotsValues),MyCrystal.natom,3)#(step, atom, xyz)
        nsteps = len(X)
        print ('\nNumber of atoms of each type is ',MyCrystal.types)

        #Projection axes, as unit vectors (rows of U)
        if AxesMode == "cart":
            U = np.eye(3)
            AxesLabels = ['x','y','z']
        elif AxesMode == "cryst":
            U = np.array(MyCrystal.rprimd,dtype=float)#Lattice vectors a, b, c of the first snapshot
            AxesLabels = ['a','b','c']
        elif AxesMode == "custom":
            U = np.array(Axes).reshape(-1,3)
            AxesLabels = [str(i+1) for i in range(len(U))]
        elif AxesMode == "tensor":
            U = TensorAxes
            AxesLabels = TensorLabels
        else :
            U = None
            AxesLabels = []
        if planearg is not None and AxesMode != "tensor":
            print('ERROR : the plane -p needs -a tensor.')
            sys.exit()
        plane = plane_directions(planearg) if planearg is not None else None
        if U is not None:
            norms = np.linalg.norm(U,axis=1)
            if np.any(norms==0.0):
                print('ERROR : the axes cannot be null vectors.')
                sys.exit()
            U = U/norms[:,None]
            Axes = U.flatten().tolist()
        nAxes = len(AxesLabels)

        maxlag = nsteps//2
        if ballistic >= maxlag :
            print('ERROR : the ballistic regime -b (',ballistic,' steps) must be shorter than half the trajectory (',maxlag,' steps).')
            sys.exit()
        lags = np.arange(ballistic,maxlag,vv)
        Instants = list(lags*TimeStep)

        times = np.array(Instants)
        if FitEnd is not None and FitEnd > lags[-1]:
            print('The end of the fit -e is beyond the last lag ; it is set to ',lags[-1],' steps.')
            FitEnd = lags[-1]

        total, proj = msd_atoms(X,lags,U,AxesMode=="cart")
        if AxesMode == "tensor":
            proj = tensor_components(proj)

        #MSD[species][0] is the total MSD, MSD[species][1+k] its component along axis k
        typat = np.array(MyCrystal.typat)
        MSDel = msd_elements(total,proj,typat,MyCrystal.ntypat)

        #Fit window of each element (analyze_msd.default_window, as analyze_msd.py) : from the end of its cage regime (or -b) to 4 times its
        #start, 7.5 - 37.5 % of the run (or -e) ; its axes and tensor components take the window of its total MSD
        windows = []
        for itypat in range(MyCrystal.ntypat):
            tmin, tmax, note = default_window(times,MSDel[itypat][0],None if autostart else ballistic*TimeStep,None if FitEnd is None else FitEnd*TimeStep)
            if np.sum((times >= tmin) & (times <= tmax)) < 3 :
                print('ERROR : the fit window of ',MyCrystal.elements[itypat],' from ',tmin,' to ',tmax,' fs must contain at least 3 time lags. Set the start -b or the end -e of the fit.')
                sys.exit()
            if note != '':
                print('WARNING :',MyCrystal.elements[itypat],':',note)
            windows.append((tmin,tmax,note))

        #MSD of the blocks of the trajectory, for the errors on the diffusion coefficients : for each element the most blocks (nBlocks at most,
        #2 at least) whose fit, up to 0.75 of their last lag, reaches 1.5 times the start of its window (a later window needs longer blocks)
        def block_lags(nb):
            return np.arange(ballistic,(nsteps//nb)//2,vv)
        nblocks = {}                                                    #element -> number of blocks
        if nBlocks > 1 :
            for itypat in range(MyCrystal.ntypat):
                nb = nBlocks
                while nb > 2 and (len(block_lags(nb)) < 3 or fit_end(block_lags(nb)*TimeStep) < BLOCK_REACH*windows[itypat][0]) :
                    nb -= 1
                bl = block_lags(nb)
                if len(bl) == 0 or np.sum(bl <= 0.75*bl[-1]) < 3 :
                    print('WARNING : the blocks are too short for ',MyCrystal.elements[itypat],' ; no errors on its D. Use fewer blocks -n or a smaller -b.')
                else :
                    nblocks[itypat] = nb
        BlockMSD = {}                                                   #element -> one array (1+nAxes, lags of its blocks) per block
        for nb in sorted(set(nblocks.values()),reverse=True):
            group = [itypat for itypat in nblocks if nblocks[itypat] == nb]
            atoms = np.isin(typat,group)
            blocklen = nsteps//nb
            print('Calculating the MSD of ',nb,' blocks of ',blocklen,' steps for ',','.join(MyCrystal.elements[itypat] for itypat in group))
            for kk in range(nb):
                tb, pb = msd_atoms(X[kk*blocklen:(kk+1)*blocklen][:,atoms],block_lags(nb),U,AxesMode=="cart",progress=False)
                if AxesMode == "tensor":
                    pb = tensor_components(pb)
                for itypat in group:
                    sel = typat[atoms] == itypat
                    BlockMSD.setdefault(itypat,[]).append(np.array([tb[:,sel].mean(axis=1)]+[pb[:,sel,k].mean(axis=1) for k in range(nAxes)]))
        if nBlocks > 1 and len(set(nblocks.values())) > 1 :
            print('The fit windows need longer blocks for some elements : '+', '.join(MyCrystal.elements[itypat]+' '+str(nb) for itypat,nb in sorted(nblocks.items()))+' blocks.')
        if Mode == "atoms":
            MSDat = np.zeros((MyCrystal.natom,1+nAxes,len(lags)))
            for iatom in range(MyCrystal.natom):
                MSDat[iatom][0] = total[:,iatom]
                for kk in range(nAxes):
                    MSDat[iatom][1+kk] = proj[:,iatom,kk]

        #Column labels and data
        labels = []
        columns = []
        if Mode == "atoms":
            indexat = [0 for _ in range(MyCrystal.ntypat)]
            for iatom in range(MyCrystal.natom):
                name = MyCrystal.elements[MyCrystal.typat[iatom]]+str(indexat[MyCrystal.typat[iatom]])#Atoms are numbered within each element
                indexat[MyCrystal.typat[iatom]] += 1
                labels += [name]+[name+'_'+lab for lab in AxesLabels]
                columns += list(MSDat[iatom])
        ellabels = []
        for itypat in range(MyCrystal.ntypat):
            ellabels += [MyCrystal.elements[itypat]]+[MyCrystal.elements[itypat]+'_'+lab for lab in AxesLabels]
            columns += list(MSDel[itypat])
        labels += ellabels

        msdfile = base + '.msd.dat'
        f = open(msdfile,'w')
        f.write('# MSD from '+umdfile+' : '+str(nsteps)+' snapshots'+(' from snapshot '+str(first) if first else '')+(' every '+str(sampling) if sampling > 1 else '')+', timestep '+str(TimeStep)+' fs, all time origins, lags from '+str(ballistic)+' to '+str(lags[-1])+' steps every '+str(vv)+' ; mode '+Mode+'\n')
        if U is not None:
            f.write('# axes (unit vectors) : '+' ; '.join(lab+' = '+np.array2string(u,precision=6,separator=',') for lab,u in zip(AxesLabels,U))+'\n')
        f.write('time_(fs)\t'+'\t'.join(labels)+'\n')
        for ii in range(len(lags)):
            f.write(str(Instants[ii])+'\t'+'\t'.join(str(col[ii]) for col in columns)+'\n')
        f.close()
        print ('MSDs for '+Mode+' printed in file ',msdfile)

        if BlockMSD != {}:
            blockfile = base + '.msd.blocks.dat'
            longest = block_lags(min(nblocks.values()))                #the lags of the longest blocks ; nan beyond the lags of shorter ones
            f = open(blockfile,'w')
            if len(set(nblocks.values())) == 1 :
                f.write('# MSD of '+str(max(nblocks.values()))+' consecutive blocks of '+str(nsteps//max(nblocks.values()))+' steps of '+umdfile+', for the errors on the diffusion coefficients\n')
            else :
                f.write('# MSD of consecutive blocks of '+umdfile+', for the errors on the diffusion coefficients : '+', '.join(MyCrystal.elements[itypat]+' '+str(nb)+' blocks of '+str(nsteps//nb)+' steps' for itypat,nb in sorted(nblocks.items()))+' ; nan beyond the half of the blocks of an element\n')
            f.write('time_(fs)\t'+'\t'.join(ellabels[itypat*(1+nAxes)+jj]+'#'+str(kk+1) for itypat in sorted(nblocks) for jj in range(1+nAxes) for kk in range(nblocks[itypat]))+'\n')
            for ii in range(len(longest)):
                f.write(str(longest[ii]*TimeStep)+'\t'+'\t'.join((str(BlockMSD[itypat][kk][jj][ii]) if ii < BlockMSD[itypat][kk].shape[1] else 'nan') for itypat in sorted(nblocks) for jj in range(1+nAxes) for kk in range(nblocks[itypat]))+'\n')
            f.close()
            print ('MSDs of the blocks printed in file ',blockfile)

        #Diffusion coefficients : linear fit of the MSD of each element over its window
        if autostart and FitEnd is None :
            fitstart = 'the end of the cage regime of each element (the slope over [t, 2t] within '+str(int(100*CAGE_EXCESS))+' % of the late slope, after the end of the ballistic regime) to '+str(int(END_FACTOR))+' times the start, 7.5 - 37.5 % of the run'
        else :
            fitstart = (('the end of the cage regime of each element' if autostart else str(ballistic*TimeStep)+' fs (-b)')+' to '
                        +(str(int(END_FACTOR))+' times the start, 7.5 - 37.5 % of the run' if FitEnd is None else str(FitEnd*TimeStep)+' fs (-e)'))
        difffile = base + '.diffusion.dat'
        f = open(difffile,'w')
        if BlockMSD != {}:
            errorstring = 'error from the spread of D over the blocks of '+(str(nsteps//list(nblocks.values())[0])+' steps' if len(set(nblocks.values())) == 1 else 'each element')+' : '+', '.join(MyCrystal.elements[itypat]+' '+str(nb) for itypat,nb in sorted(nblocks.items()))
        else :
            errorstring = 'error = standard error of the slope of the fit (underestimated : the MSD points are correlated)'
        f.write('# Diffusion coefficients from '+msdfile+' : linear fit of the MSD from '+fitstart+' (columns fit_start_(fs), fit_end_(fs)) ; D = slope/6 (total) or slope/2 (along one axis) ; '+errorstring+'\n')
        f.write('column\tD_(m2/s)\tD_error_(m2/s)\tR_squared\talpha\tfit_start_(fs)\tfit_end_(fs)\n')
        print ('\nDiffusion coefficients, fit from '+fitstart+' ; '+errorstring)
        print ('{:<10s}{:>14s}{:>14s}{:>10s}{:>8s}{:>12s}{:>12s}'.format('column','D (m2/s)','error','R^2','alpha','start (fs)','end (fs)'))
        icol = 0
        lowalpha = False
        caged = []          #elements whose atoms do not leave their cage over the run
        Dtensor = []        #6 components of each element (tensor mode), on the full trajectory and on each block
        Dtensorblocks = []
        tmins, tmaxs, tends = [], [], []
        for itypat in range(MyCrystal.ntypat):
            tmin, tmax, note = windows[itypat]
            blocks = BlockMSD.get(itypat,[])
            blocktimes = block_lags(nblocks[itypat])*TimeStep if blocks != [] else np.array([])
            tend = min(fit_end(blocktimes),tmax) if blocks != [] else tmax
            tmins.append(tmin)
            tmaxs.append(tmax)
            tends.append(tend)
            for jj in range(1+nAxes):
                lab = ellabels[icol]
                icol += 1
                dimension = 3 if jj == 0 else 1
                D, D_err, R2, slope, intercept = calculation_diffusivities(times,MSDel[itypat][jj],tmin,dimension,tmax)
                if blocks != []:
                    D_err = block_diffusivity_error(blocktimes,[block[jj] for block in blocks],tmin,tmax,dimension)
                offdiagonal = AxesMode == "tensor" and jj > 3          #<dr_i dr_j> with i != j : of any sign, no exponent
                alpha = float('nan') if offdiagonal else linear_exponent(times,MSDel[itypat][jj],tmin,tmax)#1 for normal diffusion, < 1 if the MSD still curves down
                if jj == 0 and cage_warning(slope,intercept,tmin,tmax) != '':
                    caged.append(MyCrystal.elements[itypat])
                f.write(lab+'\t'+str(D)+'\t'+str(D_err)+'\t'+str(R2)+'\t'+str(alpha)+'\t'+str(tmin)+'\t'+str(tmax)+'\n')
                print ('{:<10s}{:>14.4e}{:>14.4e}{:>10.4f}{:>8.2f}{:>12.1f}{:>12.1f}'.format(lab,D,D_err,R2,alpha,tmin,tmax))
                if not offdiagonal and regime_warning(alpha) != '':
                    lowalpha = True
            if AxesMode == "tensor":
                Dtensor.append([calculation_diffusivities(times,MSDel[itypat][1+k],tmin,1,tmax)[0] for k in range(6)])
                blockfit = blocks != [] and np.sum((blocktimes >= tmin) & (blocktimes <= tend)) >= 3   #the block fits reach the window
                Dtensorblocks.append([[calculation_diffusivities(blocktimes,block[1+k],tmin,1,tend)[0] for k in range(6)] for block in blocks] if blockfit else [])
        f.close()
        print ('Diffusion coefficients printed in file ',difffile)
        if AxesMode == "tensor":
            print('')
            write_tensor(base+'.diffusion.tensor.dat',umdfile,MyCrystal.elements,Dtensor,Dtensorblocks,tmins,tmaxs,tends,plane)
        noerror = [MyCrystal.elements[itypat] for itypat in nblocks if np.sum((block_lags(nblocks[itypat])*TimeStep >= tmins[itypat]) & (block_lags(nblocks[itypat])*TimeStep <= tends[itypat])) < 3]
        if noerror:
            print ('WARNING : no error on D for',','.join(noerror),': their fit starts after the end of the block fits. Use fewer blocks -n.')
        unresolved = [el for el,w in zip(MyCrystal.elements,windows) if w[2].startswith('the slope of the MSD still comes down')]
        if unresolved:
            print ('WARNING : the run is too short for the linear regime of',','.join(unresolved),': their D, fitted over the late window, are upper bounds.')
        if caged:
            print ('WARNING : the MSD of',','.join(caged),'grows less over the fit window than its offset (the cage of the neighbours) : these atoms')
            print ('          stay in their cage over the run (a solid ?), and their D is not significant.')
        if lowalpha:
            print ('WARNING : alpha is outside 0.9-1.1 for some columns : the MSD is not linear over the fit window (MSD - c ~ t^alpha, c the offset of the cage) ;')
            print ('          alpha < 0.9 (still caged) : consider a later start -b, or a longer run ; alpha > 1.1 (ballistic) : consider a later start -b and end -e.')

        end=time.time()
        print("runtime :",end-start)

        if Mode == "atoms":
            return [msdfile,MSDat,Instants,MyCrystal.elements,Axes]
        return [msdfile,MSDel,Instants,MyCrystal.elements,Axes]

    else:
        umdpf.missing_umd(umdfile)
        sys.exit()


if __name__ == "__main__":
    if not umdpf.run_on_all(sys.argv[1:],main):#-f all : every UMD file of the folder
        main(sys.argv[1:])
