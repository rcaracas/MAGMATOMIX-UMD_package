#!/usr/bin/env python3
###
#AUTHORS: RAZVAN CARACAS
###
#Converts an ABINIT molecular dynamics run into a UMD file, from its history file <run>_HIST.nc (netCDF ; every version that writes it, any cell) or
#from its main text output (layout of ABINIT 6.4.1, ionmov 9, constant cell ; other layouts are refused or flagged).

import sys,getopt,os.path,re
import numpy as np
import crystallography as cr
import umd_processes_fast as umdpf
from vibrations_umd import KB,AMU_A2FS2

BOHR = 0.529177210903               #bohr in A
HARTREE = 27.211386245988           #Hartree in eV
AUTIME = 2.418884326505E-02         #atomic unit of time in fs
EVA3_GPA = 160.2176634              #eV/A^3 in GPa
HAB3_GPA = HARTREE/BOHR**3*EVA3_GPA #Hartree/bohr^3 in GPa
CHECKED_IONMOV = (9,)               #the layout of the MD output was checked on these values of ionmov (the positions, forces and velocities of the first block of a step belong together)
FILL = 1.0E30                       #a value of a netCDF file that was never written holds the fill value, 9.97e36
SHIFTRECORDS = 200                  #records of a HIST file used to find which record holds the velocities of the positions of a record


def read_input(FileName):#The input variables echoed by ABINIT (-outvars), the cell (R(1..3), bohr) and the zion of the pseudopotentials, up to the first MD step
    variables = {}
    cell = []
    zion = []
    inoutvars = False
    foundstep = False
    keyword = ''
    with open(FileName,'r') as ff:
        for line in ff:
            if line.startswith(' MOLDYN STEP NUMBER'):
                foundstep = True
                break
            if '-outvars: echo values of preprocessed' in line:
                inoutvars = True
                continue
            if inoutvars and (line.startswith('====') or 'chkinp' in line):
                inoutvars = False
            if inoutvars:
                entry = line.split()
                if len(entry) > 0 and entry[0] in ('P','-'):      #memory and parallelism flags in front of the variable
                    entry = entry[1:]
                if len(entry) > 0 and entry[0][0].isalpha():
                    keyword = entry[0]
                    variables[keyword] = entry[1:]
                elif keyword != '':
                    variables[keyword] += entry
            match = re.search(r'R\(\d\)=\s*(\S+)\s+(\S+)\s+(\S+)\s+G\(\d\)',line)
            if match and len(cell) < 3:
                cell.append([float(match.group(ii)) for ii in (1,2,3)])
            if 'znucl, zion, pspdat' in line:
                zion.append(float(line.split()[1]))
    return(variables,cell,zion,foundstep)


def read_block(ff,natom):#The natom lines of three numbers following a title line ; None when the file ends before
    try:
        block = [[float(x) for x in ff.readline().split()] for _ in range(natom)]
        return np.array(block,dtype=float).reshape(natom,3)
    except ValueError:
        return None


def read_abinit(FileName,InitialStep,SkipStep,OutBase=None):
    OutBase = FileName if OutBase is None else OutBase
    print ('Reading ABINIT output file ',FileName,' from initial step ',InitialStep,' writing every ',SkipStep)
    (variables,cell,zion,foundstep) = read_input(FileName)
    if 'ndtset' in variables:
        print('Error. This output has several datasets (ndtset) : give a run of one dataset.')
        sys.exit(1)
    if not foundstep or 'natom' not in variables or 'dtion' not in variables or len(cell) < 3:
        print('Error. No "MOLDYN STEP NUMBER" line or no input variables in ',FileName,' : not a molecular dynamics run in the layout of ABINIT 6.4.1,')
        print('the only text layout read. Newer versions of ABINIT print the MD steps differently : give the history file of the run, <run>_HIST.nc, instead.')
        sys.exit(1)
    if int(variables.get('optcell',['0'])[0]) != 0:
        print('Error. Variable cell (optcell ',variables['optcell'][0],') : not handled yet, no such run was available to check the output of the cell.')
        sys.exit(1)
    ionmov = int(variables['ionmov'][0])
    if ionmov not in CHECKED_IONMOV:
        print('WARNING : ionmov ',ionmov,' was not checked (only ionmov ',CHECKED_IONMOV,'). Check that the velocities belong to the positions of each snapshot.')

    MyCrystal = cr.Lattice()
    natom = int(variables['natom'][0])
    typat_in = np.array([int(x)-1 for x in variables['typat']])
    order = np.argsort(typat_in,kind='stable')          #the atoms of the UMD file are grouped by element ; ABINIT keeps the order of the input
    MyCrystal.natom = natom
    MyCrystal.ntypat = int(variables['ntypat'][0])
    MyCrystal.types = [int(np.sum(typat_in == ii)) for ii in range(MyCrystal.ntypat)]
    MyCrystal.typat = typat_in[order].tolist()
    MyCrystal.elements = [cr.Elements2rest(int(round(float(x))))[1] for x in variables['znucl'][:MyCrystal.ntypat]]
    MyCrystal.masses = [float(x) for x in variables['amu'][:MyCrystal.ntypat]]
    MyCrystal.zelec = zion[:MyCrystal.ntypat]
    MyCrystal.noelectrons = sum(zz*nn for zz,nn in zip(MyCrystal.zelec,MyCrystal.types)) - float(variables.get('charge',['0.0'])[0])
    MyCrystal.atoms = [cr.Atom() for _ in range(natom)]
    MyCrystal.rprimd = (np.array(cell)*BOHR).tolist()
    MyCrystal.acell = np.linalg.norm(MyCrystal.rprimd,axis=1).tolist()
    MyCrystal.gprimd = MyCrystal.makegprimd()
    mass = np.array(MyCrystal.masses)[MyCrystal.typat]  #ABINIT's masses, getdensity below sets those of the table
    volume = MyCrystal.makevolume()
    rprimd = np.array(MyCrystal.rprimd)
    gprimd = np.array(MyCrystal.gprimd)
    dtion = float(variables['dtion'][0])                #atomic units
    TimeStep = round(dtion*AUTIME,6)                    #fs
    print ('Total number of atoms = ',natom,' elements ',MyCrystal.elements,' numbers ',MyCrystal.types,' time step ',TimeStep,' fs')
    open(OutBase + '.umd.dat','w').close()
    umdpf.print_header(OutBase,MyCrystal,'ABINIT : the UMD file originated from an ABINIT ab initio molecular dynamics simulation')
    MyCrystal.density = MyCrystal.getdensity()

    xcart = xnext = forces = vels = sigma = oldx = diffcoords = None
    magnetization = 0.0
    hasmagn = False
    written = 0
    lastwritten = -1
    unconverged = 0
    nostress = 0
    sumT = 0.0
    nT = 0
    target = []
    entropy = None
    with open(FileName,'r') as ff:
        while True:
            line = ff.readline()
            if not line: break
            entry = line.split()
            if len(entry) == 0:
                continue
            if line.startswith(' MOLDYN STEP NUMBER'):
                xcart = xnext = forces = vels = sigma = None
            elif entry[0] == 'iter' and 'Etot(hartree)' in entry:
                hasmagn = entry[-1] == 'magn'
            elif entry[0] == 'ETOT' and hasmagn:
                magnetization = float(entry[-1])
            elif 'was not enough SCF cycles to converge' in line:
                unconverged += 1
            elif entry[0] == '-kT*entropy':
                entropy = -float(entry[-1])*HARTREE
            elif 'Cartesian components of stress tensor (hartree/bohr^3)' in line and xcart is None:
                #the stress comes before the first block of the step ; sigma(1 1) sigma(3 2) / sigma(2 2) sigma(3 1) / sigma(3 3) sigma(2 1)
                rows = [ff.readline().split('=') for _ in range(3)]
                if all(len(row) == 3 for row in rows):
                    sigma = [float(row[1].split()[0]) for row in rows] + [float(row[2]) for row in rows]
            elif 'Cartesian coordinates (xcart)' in line:
                #each step prints two blocks, before and after the positions are moved : the positions of the second are those of the next step
                if xcart is None:
                    xcart = read_block(ff,natom)
                elif xnext is None:
                    xnext = read_block(ff,natom)
            elif 'Cartesian forces (fcart)' in line and forces is None:
                forces = read_block(ff,natom)
            elif 'Cartesian velocities (vel)' in line and vels is None:
                #those of the first block are centered on its positions (they follow 1/2 (forward + backward differences)) ;
                #those of the second, and the EKIN printed at the end of the step, belong to the next step
                vels = read_block(ff,natom)
            elif 'At the end of Moldyn step' in line:
                istep = int(line.split('step')[1].split(',')[0])
                potential = float(line.split('POT.En.=')[1].split()[0])*HARTREE
                ff.readline()
                temperatureline = ff.readline().split('=')
                if len(temperatureline) == 2:
                    target.append(float(temperatureline[1].split()[0]))
                if istep < InitialStep or xcart is None or forces is None or vels is None:
                    continue
                #the unwrapping is done at every MD step, also those not written (-s SkipStep) ; nearest image in reduced coordinates, for any cell
                x = xcart[order]*BOHR
                if oldx is None:
                    diffcoords = x.copy()
                else:
                    dcart = x - oldx
                    dcart -= np.rint(dcart @ gprimd.T) @ rprimd
                    diffcoords = diffcoords + dcart
                oldx = x
                #velocities in atomic units = bohr / atomic time ; the first step has none (they are initialized after its first block): forward difference
                if vels.any():
                    v = vels[order]*BOHR/AUTIME
                elif xnext is not None:
                    v = (xnext[order]-xcart[order])*BOHR/(dtion*AUTIME)
                else:
                    v = vels[order]
                kinetic = 0.5*AMU_A2FS2*np.sum(mass[:,None]*v*v)
                sumT += 2.0*kinetic/(3.0*natom*KB)
                nT += 1
                if (istep - InitialStep) % SkipStep != 0:
                    continue
                xred = x @ gprimd.T
                xred -= np.floor(xred)
                wrapped = xred @ rprimd
                f = forces[order]*HARTREE/BOHR
                for iatom in range(natom):
                    atom = MyCrystal.atoms[iatom]
                    atom.xred = xred[iatom].tolist()
                    atom.xcart = wrapped[iatom].tolist()
                    atom.vels = v[iatom].tolist()
                    atom.forces = f[iatom].tolist()
                MyCrystal.toten = potential                         #POT.En. = the free energy Etotal
                MyCrystal.electronicentropy = 0.0                   #ABINIT prints -kT*entropy at the end of the run only
                MyCrystal.kineticenergy = kinetic
                MyCrystal.internalenergy = potential + kinetic
                MyCrystal.energywithdrift = MyCrystal.internalenergy
                #3N degrees of freedom, as ABINIT (TKA of the end of each step)
                MyCrystal.temperature = 2.0*kinetic/(3.0*natom*KB)
                MyCrystal.magnetization = magnetization
                if sigma is None:
                    nostress += 1
                    MyCrystal.stress = [0.0 for _ in range(6)]
                    MyCrystal.pressure = 0.0
                else:
                    #UMD = positive in compression with the kinetic part, as the Total+kin. of VASP ; ABINIT's sigma = positive in tension, without the kinetic part
                    kin = AMU_A2FS2*EVA3_GPA/volume*np.array([np.sum(mass*v[:,ii]*v[:,jj]) for ii,jj in ((0,0),(1,1),(2,2),(0,1),(1,2),(2,0))])
                    #sigma = xx yy zz yz zx xy
                    MyCrystal.stress = (-HAB3_GPA*np.array([sigma[0],sigma[1],sigma[2],sigma[5],sigma[3],sigma[4]]) + kin).tolist()
                    MyCrystal.pressure = sum(MyCrystal.stress[:3])/3.0
                MyCrystal.enthalpy = MyCrystal.internalenergy + MyCrystal.pressure*volume/EVA3_GPA
                umdpf.print_snapshots(OutBase,MyCrystal,TimeStep*SkipStep,(istep-InitialStep)*TimeStep,diffcoords)
                written += 1
                lastwritten = istep
    if written == 0:
        print('WARNING : no snapshot written : the run has no complete MD step from step ',InitialStep)
        return(0.0,TimeStep)
    if entropy is not None:
        print('ABINIT prints the electronic entropy only at the end of the run (T S = ',round(entropy,3),' eV in the last step) : ElectronicEntropy is 0 in every snapshot, and InternalEnergy = free energy + kinetic energy')
    if unconverged > 0:
        print('WARNING : ',unconverged,' MD steps ended with their SCF cycle not converged')
    if nostress > 0:
        print('WARNING : ',nostress,' snapshots have no stress tensor in the output : StressTensor and Pressure 0 there')
    meanT = sumT/nT
    print('Mean kinetic temperature ',round(meanT,1),' K')
    if len(target) > 0 and (meanT < 0.9*min(target) or meanT > 1.1*max(target)):
        print('WARNING : the run asked for ',min(target),' to ',max(target),' K (mditemp, mdftemp) : the kinetic temperature is far from it, the thermostat does not hold the run there')
    return((lastwritten-InitialStep)*TimeStep,TimeStep)

class Hist:#The variables of a history file of ABINIT, <run>_HIST.nc. Classic netCDF (the format ABINIT writes) is read by scipy, record by record (memory map) ;
    #netCDF-4 / HDF5 by the netCDF4 or h5py module, when one is installed
    def __init__(self,FileName):
        with open(FileName,'rb') as ff:
            magic = ff.read(4)
        self.scipy = magic[:3] == b'CDF' and magic[3] in (1,2)
        if self.scipy:
            from scipy.io import netcdf_file
            try:
                self.file = netcdf_file(FileName,'r',mmap=True)
            except Exception as error:
                print('Error. ',FileName,' cannot be read as a netCDF file (',error,') : the file is cut short or damaged.')
                sys.exit(1)
            self.variables = self.file.variables
        else:
            try:
                import netCDF4
                self.file = netCDF4.Dataset(FileName,'r')
                self.file.set_auto_mask(False)
                self.variables = self.file.variables
            except ImportError:
                try:
                    import h5py
                    self.file = h5py.File(FileName,'r')
                    self.variables = self.file
                except (ImportError,OSError):
                    print('Error. ',FileName,' is a netCDF-4 (HDF5) file : install the Python module netCDF4 or h5py to read it (pip install h5py),')
                    print('or convert it to classic netCDF with the netCDF tools : nccopy -k classic ',FileName,' <new file>')
                    sys.exit(1)
    def has(self,name):
        return name in self.variables
    def records(self,name):#number of records of a variable
        return int(self.variables[name].shape[0])
    def whole(self,name):#a variable, whole (the small ones : one or a few numbers per record)
        return np.array(self.variables[name][...],dtype=float)
    def record(self,name,index):#one record of a variable, a copy
        return np.array(self.variables[name][index],dtype=float)
    def close(self):
        self.variables = None
        self.file.close()


def is_netcdf(FileName):#netCDF classic (CDF) or netCDF-4 (HDF5) ; else the text output
    with open(FileName,'rb') as ff:
        magic = ff.read(4)
    return magic[:3] == b'CDF' or magic == b'\x89HDF'


def velocity_shift(hist,nrec,dtion,positions):#The record of the velocities that belong to the positions of record i is i + shift : ABINIT writes into a record
    #the positions it has just moved together with velocities and a kinetic energy computed before the move, or not, depending on the algorithm (ionmov), which
    #is not in the file. Found here from the file itself : the velocities at the positions of record i follow the central difference of the positions of
    #records i-1 and i+1 (nearest image in reduced coordinates, in the cell of record i). Returns shift and the misfits {shift : rms difference / rms velocity}
    nused = min(nrec,SHIFTRECORDS)
    xred = [positions(i) for i in range(nused)]
    vels = [hist.record('vel',i) for i in range(nused)]
    misfit = {}
    for shift in (-1,0,1):
        d2 = v2 = 0.0
        for i in range(1,nused-1):
            if not (0 <= i+shift < nused) or not vels[i+shift].any() or np.abs(vels[i+shift]).max() > FILL:
                continue
            ds = xred[i+1] - xred[i-1]
            central = ((ds - np.rint(ds)) @ hist.record('rprimd',i))/(2.0*dtion)
            d2 += np.sum((central - vels[i+shift])**2)
            v2 += np.sum(vels[i+shift]**2)
        if v2 > 0.0:
            misfit[shift] = float(np.sqrt(d2/v2))
    if len(misfit) == 0:
        return (0,misfit)
    return (min(misfit,key=misfit.get),misfit)


def read_hist(FileName,InitialStep,SkipStep,OutBase=None,ElectronicT=None):
    OutBase = FileName if OutBase is None else OutBase
    print ('Reading ABINIT history file ',FileName,' from initial step ',InitialStep,' writing every ',SkipStep)
    hist = Hist(FileName)
    missing = [name for name in ('typat','znucl','amu','dtion','rprimd','vel','etotal') if not hist.has(name)]
    if not hist.has('xred') and not hist.has('xcart'):
        missing.append('xred')
    if len(missing) > 0:
        print('Error. ',FileName,' has no variable ',', '.join(missing),' : not the history file (HIST.nc) of an ABINIT molecular dynamics run,')
        print('or the file of a version of ABINIT that did not write them.')
        hist.close()
        sys.exit(1)
    typat_in = np.rint(hist.whole('typat')).astype(int) - 1
    znucl = hist.whole('znucl').ravel()
    amu = hist.whole('amu').ravel()
    natom = len(typat_in)
    ntypat = len(amu)
    if len(znucl) != ntypat or typat_in.min() < 0 or typat_in.max() >= ntypat:
        print('Error. ',len(znucl),' pseudopotentials for ',ntypat,' types of atoms (alchemical mixing ?) : the elements of the atoms are not known from this file.')
        hist.close()
        sys.exit(1)
    dtion = float(hist.whole('dtion'))                  #atomic units
    nrec = hist.records('rprimd')
    if nrec == 0 or dtion <= 0.0:
        print('Error. ',FileName,' has no record, or no time step (dtion ',dtion,') : not a molecular dynamics run.')
        hist.close()
        sys.exit(1)
    cells = hist.whole('rprimd')*BOHR                   #rows a, b, c of every record
    etotal = hist.whole('etotal')
    entropy = hist.whole('entropy') if hist.has('entropy') else np.zeros(nrec)
    entropy[np.abs(entropy) > FILL] = 0.0
    strten = hist.whole('strten') if hist.has('strten') else np.full((nrec,6),2.0*FILL)
    ekin = hist.whole('ekin') if hist.has('ekin') else None
    mdtemp = hist.whole('mdtemp').ravel().tolist() if hist.has('mdtemp') else None
    hasforces = hist.has('fcart')
    if hist.has('xred'):
        positions = lambda i: hist.record('xred',i)
    else:
        positions = lambda i: hist.record('xcart',i) @ np.linalg.inv(hist.record('rprimd',i))

    order = np.argsort(typat_in,kind='stable')          #the atoms of the UMD file are grouped by element ; ABINIT keeps the order of the input
    MyCrystal = cr.Lattice()
    MyCrystal.natom = natom
    MyCrystal.ntypat = ntypat
    MyCrystal.types = [int(np.sum(typat_in == ii)) for ii in range(ntypat)]
    MyCrystal.typat = typat_in[order].tolist()
    MyCrystal.elements = [cr.Elements2rest(int(round(x)))[1] for x in znucl]
    MyCrystal.masses = [float(x) for x in amu]
    MyCrystal.zelec = [0.0 for _ in range(ntypat)]      #the charges of the pseudopotentials are not in the history file
    MyCrystal.noelectrons = 0.0
    MyCrystal.atoms = [cr.Atom() for _ in range(natom)]
    mass = amu[typat_in[order]]
    TimeStep = round(dtion*AUTIME,6)                    #fs
    print ('Total number of atoms = ',natom,' elements ',MyCrystal.elements,' numbers ',MyCrystal.types,' time step ',TimeStep,' fs, ',nrec,' records')

    (shift,misfit) = velocity_shift(hist,nrec,dtion,positions)
    if len(misfit) == 0:
        print('WARNING : too few records with velocities to check which record holds the velocities of the positions of a record : taken from the same record')
    else:
        print('Velocities against the central differences of the positions (rms difference / rms velocity), by record of the velocities :')
        print('   '+' ; '.join({-1:'the one before',0:'the same',1:'the next one'}[k]+' '+('%.4f' % misfit[k]) for k in sorted(misfit)))
        print('   -> the velocities and the kinetic energy of the positions of a record are those of '+{-1:'the record before',0:'the same record',1:'the next record'}[shift])
        if misfit[shift] > 0.1:
            print('WARNING : the velocities do not follow the positions in any of the three (the best misfit is ',round(misfit[shift],3),') : check them')
    #degrees of freedom of the temperature : 3N, less 3 when the centre of mass is at rest, less 1 when the kinetic energy is held constant (isokinetic ensemble)
    isokinetic = False
    if ekin is not None:
        positive = ekin[(ekin > 0.0) & (ekin < FILL)]
        isokinetic = len(positive) >= 3 and (positive.max()-positive.min()) < 1.0E-7*positive.mean()
    variablecell = bool(np.abs(cells-cells[0]).max() > 1.0E-9)
    if hist.has('mdtime') and nrec > 1:
        steps = np.diff(hist.whole('mdtime'))
        if not (np.allclose(steps,1.0,rtol=1.0E-6) or np.allclose(steps,dtion,rtol=1.0E-6)):
            print('WARNING : the times of the records (mdtime) are not regular : records are missing, or the run was continued with another time step.')
            print('          The times of the UMD file count one time step (dtion) per record.')

    open(OutBase + '.umd.dat','w').close()
    umdpf.print_header(OutBase,MyCrystal,'ABINIT : the UMD file originated from an ABINIT ab initio molecular dynamics simulation')
    oldxred = diffcoords = ndof = None
    written = 0
    lastwritten = InitialStep
    nostress = noforces = novels = 0
    sumT = 0.0
    nT = 0
    worstke = 0.0
    for irec in range(max(InitialStep,0),nrec):
        cell = cells[irec]
        xred = positions(irec)[order]
        #the unwrapping is done at every record, also those not written (-s SkipStep) : each move is the change of the reduced coordinates, nearest image,
        #in the cell of the record (ABINIT does not wrap the positions in a run, so this gives its positions back in a constant cell)
        if oldxred is None:
            diffcoords = xred @ cell
        else:
            ds = xred - oldxred
            diffcoords = diffcoords + (ds - np.rint(ds)) @ cell
        oldxred = xred
        jrec = irec + shift
        if jrec >= nrec:
            novels += 1                                  #the velocities of the last positions are not written yet : not a complete step
            continue
        v = hist.record('vel',jrec)[order]*BOHR/AUTIME if jrec >= 0 else np.zeros((natom,3))
        if (not v.any() or np.abs(v).max() > FILL) and irec+1 < nrec:
            #no velocities at the start of the run (they are initialized after the first record) : forward difference
            ds = positions(irec+1)[order] - xred
            v = ((ds - np.rint(ds)) @ cell)/(dtion*AUTIME)
        kinetic = 0.5*AMU_A2FS2*np.sum(mass[:,None]*v*v)
        if ndof is None:
            momentum = np.sum(mass[:,None]*v,axis=0)
            atrest = 0.5*AMU_A2FS2*np.sum(momentum**2)/mass.sum() < 1.0E-8*kinetic
            ndof = 3*natom - (3 if atrest else 0) - (1 if isokinetic else 0)
        temperature = 2.0*kinetic/(ndof*KB)
        sumT += temperature
        nT += 1
        if ekin is not None and 0 <= jrec and 0.0 < ekin[jrec] < FILL and kinetic > 0.0:
            worstke = max(worstke,abs(kinetic/(ekin[jrec]*HARTREE)-1.0))
        if (irec - InitialStep) % SkipStep != 0:
            continue
        volume = abs(np.linalg.det(cell))
        wrapped = xred - np.floor(xred)
        xcart = wrapped @ cell
        if hasforces:
            f = hist.record('fcart',irec)[order]*HARTREE/BOHR
            if np.abs(f).max() > FILL*HARTREE/BOHR:
                f = np.zeros((natom,3))
                noforces += 1
        else:
            f = np.zeros((natom,3))
            noforces += 1
        for iatom in range(natom):
            atom = MyCrystal.atoms[iatom]
            atom.xred = wrapped[iatom].tolist()
            atom.xcart = xcart[iatom].tolist()
            atom.vels = v[iatom].tolist()
            atom.forces = f[iatom].tolist()
        MyCrystal.rprimd = cell.tolist()
        MyCrystal.acell = np.linalg.norm(cell,axis=1).tolist()
        MyCrystal.density = float(mass.sum()/6.02214076E23/(volume*1.0E-24))
        #etotal = the free energy E - T S of the electrons, the energy the forces derive from ; entropy = S / kB
        MyCrystal.toten = etotal[irec]*HARTREE
        MyCrystal.electronicentropy = 0.0 if ElectronicT is None else KB*ElectronicT*entropy[irec]
        MyCrystal.kineticenergy = kinetic
        MyCrystal.internalenergy = MyCrystal.toten + MyCrystal.electronicentropy + kinetic
        MyCrystal.energywithdrift = MyCrystal.toten + kinetic
        MyCrystal.temperature = temperature
        sigma = strten[irec]
        if np.abs(sigma).max() > FILL:
            nostress += 1
            MyCrystal.stress = [0.0 for _ in range(6)]
            MyCrystal.pressure = 0.0
        else:
            #UMD = positive in compression with the kinetic part, as the Total+kin. of VASP ; strten of ABINIT = positive in tension, without the kinetic part,
            #xx yy zz yz xz xy
            kin = AMU_A2FS2*EVA3_GPA/volume*np.array([np.sum(mass*v[:,ii]*v[:,jj]) for ii,jj in ((0,0),(1,1),(2,2),(0,1),(1,2),(2,0))])
            MyCrystal.stress = (-HAB3_GPA*np.array([sigma[0],sigma[1],sigma[2],sigma[5],sigma[3],sigma[4]]) + kin).tolist()
            MyCrystal.pressure = sum(MyCrystal.stress[:3])/3.0
        MyCrystal.enthalpy = MyCrystal.internalenergy + MyCrystal.pressure*volume/EVA3_GPA
        umdpf.print_snapshots(OutBase,MyCrystal,round(TimeStep*SkipStep,6),round((irec-InitialStep)*TimeStep,6),diffcoords)
        written += 1
        lastwritten = irec
    hist.close()
    if written == 0:
        print('WARNING : no snapshot written : the file has no complete MD step from step ',InitialStep)
        return(0.0,TimeStep)
    print(written,' snapshots written')
    if novels > 0:
        print('The last record has positions whose velocities are not written yet (they come with the next record) : left out')
    if ekin is not None:
        print('Kinetic energy of the velocities against the ekin of the file : largest relative difference ','%.1e' % worstke)
    print('Mean kinetic temperature ',round(sumT/nT,1),' K, with ',ndof,' degrees of freedom (3N = ',3*natom,')'+
          (' : centre of mass at rest' if ndof < 3*natom else '')+(', kinetic energy held constant (isokinetic ensemble)' if isokinetic else ''))
    if mdtemp is not None:
        print('Temperatures of the thermostat (mdtemp) : ',' '.join(str(x) for x in mdtemp),' K')
    if variablecell:
        print('Note : the cell changes during the run. The cell of every record is used ; this was checked on files written for the tests, not yet on a real run.')
    if np.abs(entropy).max() > 0.0:
        if ElectronicT is None:
            print('Electronic entropy : S = ',round(float(entropy[lastwritten]),3),' kB in the last snapshot. The temperature of the electrons (tsmear) is not in the history file :')
            print('   ElectronicEntropy is 0 in every snapshot and InternalEnergy = free energy + kinetic energy. Give -e <temperature of the electrons in K>')
            print('   to have ElectronicEntropy = T S and InternalEnergy = free energy + T S + kinetic energy.')
        else:
            print('Electronic entropy : T S = ',round(KB*ElectronicT*float(entropy[lastwritten]),3),' eV in the last snapshot, for electrons at ',ElectronicT,' K')
    elif ElectronicT is not None:
        print('WARNING : -e given, but the file has no electronic entropy : ElectronicEntropy is 0')
    if nostress > 0:
        print('WARNING : ',nostress,' snapshots have no stress tensor in the file : StressTensor and Pressure 0 there')
    if noforces > 0:
        print('WARNING : ',noforces,' snapshots have no forces in the file : forces 0 there')
    return(round((lastwritten-InitialStep)*TimeStep,6),TimeStep)


def main(argv):
    FileName = ''
    InitialStep = 0
    SkipStep = 1
    umdpf.headerumd()
    OutName = ''
    ElectronicT = None
    usage = 'AbinitParser.py -f <ABINIT history file _HIST.nc, or text output> -i <InitialStep> -s <SkipStep> -e <temperature of the electrons, K> -o <UMD file>'
    try:
        opts, arg = getopt.getopt(argv,"hf:i:s:e:o:",["fABINITfile","iInitialStep","sSkipStep","eElectronicTemperature","oOutput"])
    except getopt.GetoptError:
        print (usage)
        sys.exit(2)
    for opt, arg in opts:
        if opt == '-h':
            print('AbinitParser.py program to translate ABINIT molecular dynamics runs into UMD ascii format file, <file>.umd.dat')
            print (usage)
            print ('   -f : the history file of the run, <run>_HIST.nc (netCDF ; any version of ABINIT that writes it, any cell, constant or not),')
            print ('        or its main text output (only the layout of ABINIT 6.4.1, ionmov 9, constant cell)')
            print ('   -i : first MD step written (from 0), -s : one step written out of s ; default values: -i 0 -s 1')
            print ('   -e : temperature of the electrons in K (tsmear, which is not in the history file) : ElectronicEntropy = T S and')
            print ('        InternalEnergy = free energy + T S + kinetic energy ; default : ElectronicEntropy 0, InternalEnergy = free energy + kinetic energy')
            print ('   -o : name of the UMD file ; default <file>.umd.dat')
            sys.exit()
        elif opt in ("-f", "--fABINITfile"):
            FileName = str(arg)
        elif opt in ("-i", "--iInitialStep"):
            InitialStep = int(arg)
        elif opt in ("-s", "--iSkipStep"):
            SkipStep = int(arg)
        elif opt in ("-e", "--eElectronicTemperature"):
            ElectronicT = float(arg)
        elif opt in ("-o", "--oOutput"):
            OutName = str(arg)
    if SkipStep < 1 or InitialStep < 0:
        print ('Error. -i must be 0 or more and -s 1 or more')
        sys.exit(2)
    if (os.path.isfile(FileName)):
        OutBase = FileName if OutName == '' else (OutName[:-len('.umd.dat')] if OutName.endswith('.umd.dat') else OutName)
        if is_netcdf(FileName):
            (CurrentTime,TimeStep) = read_hist(FileName,InitialStep,SkipStep,OutBase,ElectronicT)
        else:
            if ElectronicT is not None:
                print('Note : -e is used with the history file only (the text output prints the electronic entropy at the end of the run only)')
            (CurrentTime,TimeStep) = read_abinit(FileName,InitialStep,SkipStep,OutBase)
        print('Total simulation time ' + str(CurrentTime) + ' fs, done in ' + str(int(round(CurrentTime/TimeStep))) + ' steps of ' + str(TimeStep) + ' fs each.')
    else:
        print ('Error. The ABINIT file ',FileName,' does not exist : give the history file (_HIST.nc) or the text output with -f <file>')
        sys.exit(1)


if __name__ == "__main__":
   main(sys.argv[1:])
