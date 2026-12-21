#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Jun 16 12:22:44 2023

@author: Kevin Jiguet-Covex
"""


import sys, os.path, re, glob, collections, itertools, gzip, json, shutil, tempfile, atexit, signal
import crystallography as cr
from functools import partial
import concurrent.futures
import ctypes
import numpy as np
import time
import platform

LibraryName = {'Linux':'c_UMDprocess.so', 'Windows':'c_UMDprocess.dll', 'Darwin':'c_UMDprocess.dylib'}.get(platform.system(),'c_UMDprocess.so')
read_lib = ctypes.cdll.LoadLibrary(os.path.join(os.path.dirname(os.path.abspath(__file__)),LibraryName))
read_lib.defineBonds.argtypes = [ctypes.POINTER(ctypes.c_char),ctypes.c_int,ctypes.POINTER(ctypes.c_int),ctypes.POINTER(ctypes.c_int),ctypes.c_int,ctypes.c_int,ctypes.c_int]
read_lib.defineBonds.restype = ctypes.POINTER(ctypes.c_int)
read_lib.free_memory.argtypes = [ctypes.c_void_p]
read_lib.free_memory.restype = None
read_lib.umd_count.argtypes = [ctypes.c_char_p,ctypes.c_long,ctypes.POINTER(ctypes.c_long)]
read_lib.umd_count.restype = ctypes.c_long
read_lib.umd_read.argtypes = [ctypes.c_char_p,ctypes.c_long,ctypes.c_long,ctypes.c_long,ctypes.c_long,ctypes.c_int,ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p]
read_lib.umd_read.restype = ctypes.c_long
read_lib.umd_read_at.argtypes = [ctypes.c_char_p,ctypes.c_int64,ctypes.c_long,ctypes.c_long,ctypes.c_long,ctypes.c_long,ctypes.c_int,ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p]
read_lib.umd_read_at.restype = ctypes.c_long
read_lib.umd_index.argtypes = [ctypes.c_char_p,ctypes.c_long,ctypes.c_long,ctypes.c_void_p,ctypes.c_void_p]
read_lib.umd_index.restype = ctypes.c_long

#Compressed UMD files (<base>.umd.dat.gz) : umd_input decompresses one into a temporary file (in the folder of the system for temporary files, or
#TMPDIR : never next to the run, which may be in a synchronized folder), removed at the end of the run ; the script works under the name
#<base>.umd.dat, so its outputs have their usual names, next to the .gz, which is never changed. The names and their temporary files are kept in
#the environment variable UMD_GZ_INPUTS, inherited by the worker processes and by the scripts run by umd_workflow.py (decompressed once there).
_GZ_ENV = 'UMD_GZ_INPUTS'
_gz_created = []                #(name, temporary folder) decompressed by this process

def _gz_inputs():
    try:
        return json.loads(os.environ.get(_GZ_ENV,'{}'))
    except ValueError:
        return {}

def real_path(path):#The file to read for a UMD file name : the temporary decompressed copy when the run is <name>.gz, else the name itself
    entry = _gz_inputs().get(os.path.abspath(path)) if path else None
    return entry[0] if entry else path

def source_path(path):#The file the data of a UMD file name come from : <name>.gz when decompressed (for its date), else the name itself
    entry = _gz_inputs().get(os.path.abspath(path)) if path else None
    return entry[1] if entry else path

def umd_input(name):#The name under which a script works on its UMD file -f : <base>.umd.dat.gz is decompressed into a temporary file and its name
    #<base>.umd.dat is returned (read through real_path) ; any other name is returned as it is
    if not name or not name.endswith('.gz') or not os.path.isfile(name):
        return name
    logical = name[:-3]
    key = os.path.abspath(logical)
    inputs = _gz_inputs()
    if key in inputs and os.path.isfile(inputs[key][0]):
        return logical
    start = time.time()
    folder = tempfile.mkdtemp(prefix='umd_gz_')
    temp = os.path.join(folder,os.path.basename(logical))
    _gz_created.append((key,folder))
    if len(_gz_created) == 1:
        atexit.register(release_inputs)
        if signal.getsignal(signal.SIGTERM) == signal.SIG_DFL:          #killed : the temporary files are removed too
            signal.signal(signal.SIGTERM,lambda signum, frame: sys.exit(1))
    try:
        with gzip.open(name,'rb') as fi, open(temp,'wb') as fo:
            shutil.copyfileobj(fi,fo,16*2**20)
    except (OSError, EOFError) as error:
        print('Cannot decompress',name,':',error,'(a damaged .gz file, or no space left in',os.path.dirname(folder),': set TMPDIR to another folder)')
        release_inputs(key)
        sys.exit(1)
    inputs[key] = [temp,os.path.abspath(name)]
    os.environ[_GZ_ENV] = json.dumps(inputs)
    print('decompressed',name,'(%.0f MB) into a temporary file in %.1f s ; it is removed at the end' % (os.path.getsize(temp)/2**20,time.time()-start))
    return logical

def release_inputs(key=None):#Removes the temporary files decompressed by this process (key : only that of the absolute name key)
    inputs = _gz_inputs()
    for k, folder in list(_gz_created):
        if key is None or k == key:
            shutil.rmtree(folder,ignore_errors=True)
            inputs.pop(k,None)
            _gz_created.remove((k,folder))
    os.environ[_GZ_ENV] = json.dumps(inputs)

def umd_files(folder=''):#The UMD files of a folder (default the current one), sorted : *.umd.dat, and *.umd.dat.gz unless the same run is also there
    plain = glob.glob(os.path.join(folder,'*.umd.dat'))                     #uncompressed
    return sorted(plain+[f for f in glob.glob(os.path.join(folder,'*.umd.dat.gz')) if f[:-3] not in plain])


COLUMNS = {'xred':(0,3), 'xcart':(3,3), 'absxcart':(6,3), 'velocity':(9,3), 'everything':(0,12)}   #first column and number of columns of the atom lines


def read_snapshotbonds_C(octettop,octetbot,CentIndexes,AdjIndexes,File,natom,ff=None):#Converts the bonding information of a given snapshot into a list of atoms
    #the data is contained between the octets "octettop" and "octetbot" in the bonding file (ff : the file, already open)
    if ff is None:
        with open(File,"rb") as ff:
            return read_snapshotbonds_C(octettop,octetbot,CentIndexes,AdjIndexes,File,natom,ff)
    ff.seek(octettop,0)
    snapshot = ff.read(octetbot-octettop)
    CIp = (ctypes.c_int * len(CentIndexes))(*CentIndexes)
    AIp = (ctypes.c_int * len(AdjIndexes))(*AdjIndexes)
    BList = read_lib.defineBonds(snapshot,len(snapshot),CIp,AIp,len(CentIndexes)//2,len(AdjIndexes)//2,natom)
    SnapshotBondingTable = BList[2:BList[0]+1]                          #the bound atoms
    SnapshotBondIndexes = BList[BList[0]+2:BList[0]+BList[1]+2]         #where the bound atoms of each atom begin in SnapshotBondingTable
    read_lib.free_memory(BList)
    return SnapshotBondingTable,SnapshotBondIndexes

def read_bonds_batch(octets,CentIndexes,AdjIndexes,File,natom):#The bonds of a batch of snapshots of a bonding file, octets = [(top, bottom), ...]
    with open(File,"rb") as ff:
        return [read_snapshotbonds_C(top,bot,CentIndexes,AdjIndexes,File,natom,ff) for top,bot in octets]

def Octets_from_File(File,key,nlines):#Byte offsets of the snapshots of a file : after each line beginning with key, and the end of the file (nlines
    OctIndexes = []                   #lines, the atoms, follow each key line)
    File = real_path(File)
    print("Preparing the file ",File," to be read...")
    with open(File,"rb") as ff:
        key = key.encode()
        while True :
            line = ff.readline()
            if not line :
                break
            line = line.split()
            if len(line)>0 and line[0]==key:
                OctIndexes.append(ff.tell())
                for _ in range(nlines):
                    ff.readline()
        OctIndexes.append(ff.tell())
    return OctIndexes

def Crystallization(File):#The header of a UMD file (or of a bonding file) and the cell of its first snapshot : returns a Lattice (natom, ntypat, types,
    #elements, masses, zelec, typat, noelectrons, lambda_ThermoInt, origin, acell, rprim, rprimd) and the timestep (fs ; 0.0 when absent)
    MyCrystal = cr.Lattice()
    TimeStep = 0.0
    path = real_path(File)
    with (gzip.open(path,"rt") if path.endswith('.gz') else open(path,"r")) as ff:     #the header of a .gz is read without decompressing it all
        for line in ff:
            entry = line.split()
            if len(entry) == 0:
                continue
            if entry[0] == 'natom':
                MyCrystal.natom = int(entry[1])
                MyCrystal.typat = [0 for _ in range(MyCrystal.natom)]
            elif entry[0] == 'ntypat':
                MyCrystal.ntypat = int(entry[1])
                MyCrystal.types = [0 for _ in range(MyCrystal.ntypat)]
                MyCrystal.elements = ['X' for _ in range(MyCrystal.ntypat)]
                MyCrystal.masses = [1.0 for _ in range(MyCrystal.ntypat)]
                MyCrystal.zelec = [1.0 for _ in range(MyCrystal.ntypat)]
            elif entry[0] == 'no.of.electrons':
                MyCrystal.noelectrons = float(entry[1])
            elif entry[0] == 'types':
                MyCrystal.types = [int(x) for x in entry[1:MyCrystal.ntypat+1]]
            elif entry[0] == 'elements':
                MyCrystal.elements = entry[1:MyCrystal.ntypat+1]
            elif entry[0] == 'masses':
                MyCrystal.masses = [float(x) for x in entry[1:MyCrystal.ntypat+1]]
            elif entry[0] == 'Zelectrons':
                MyCrystal.zelec = [float(x) for x in entry[1:MyCrystal.ntypat+1]]
            elif entry[0] == 'typat':
                MyCrystal.typat = [int(x) for x in entry[1:MyCrystal.natom+1]]
            elif entry[0] == 'lambda_ThermoInt':
                MyCrystal.lambda_ThermoInt = float(entry[1])
            elif entry[0] == 'origin':
                MyCrystal.origin = ' '.join(entry[1:])
            elif entry[0] == 'first_snapshot':
                MyCrystal.firstsnapshot = int(entry[1])
            elif entry[0] == 'timestep':
                TimeStep = float(entry[1])
            elif entry[0] == 'acell':
                MyCrystal.acell = [float(x) for x in entry[1:4]]
            elif entry[0] in ('rprim_a','rprim_b','rprim_c'):
                MyCrystal.rprim['abc'.index(entry[0][-1])] = [float(x) for x in entry[1:4]]
            elif entry[0] in ('rprimd_a','rprimd_b','rprimd_c'):
                MyCrystal.rprimd['abc'.index(entry[0][-1])] = [float(x) for x in entry[1:4]]
            elif entry[0] in ('atoms:','step'):                         #first snapshot of a UMD file, of a bonding file
                break
    return MyCrystal, TimeStep

def count_snapshots(UMDfile,natom):#Number of complete snapshots of a UMD file (a last snapshot cut short, by a run still being written, is left out)
    total = ctypes.c_long(0)
    nsnap = read_lib.umd_count(os.fsencode(real_path(UMDfile)),natom,ctypes.byref(total))
    if nsnap < 0:
        print('Cannot open',UMDfile)
        sys.exit()
    if total.value > nsnap:
        print('WARNING : the last snapshot of',UMDfile,'is incomplete ; it is left out')
    return nsnap

def read_atoms(UMDfile,natom,first,last,sampling,col0,ncol,cells=False):#Columns col0 to col0+ncol-1 of the atom lines of the snapshots first,
    #first+sampling, ... before last (from 0), in one pass in C : array (snapshot, atom, column), and with cells the lattice vectors (rows a, b, c) of
    #each of these snapshots (rprimd, else acell, else NaN)
    nsel = max(0,-(-(last-first)//sampling))
    values = np.empty((nsel,natom,ncol))
    cellvalues = np.empty((nsel,3,3)) if cells else None
    nread = read_lib.umd_read(os.fsencode(real_path(UMDfile)),natom,first,last,sampling,col0,ncol,values.ctypes.data,cellvalues.ctypes.data if cells else None)
    if nread == -1:
        print('Cannot open',UMDfile)
        sys.exit()
    if nread < -1:
        print('ERROR : an atom line of the snapshot',first+sampling*(-2-nread),'of',UMDfile,'has fewer than',col0+ncol,'numbers, or a value that is not a number')
        sys.exit()
    if nread != nsel:
        print('ERROR :',nread,'snapshots read in',UMDfile,'instead of',nsel)
        sys.exit()
    return (values, cellvalues) if cells else values

def read_values(UMDfile,key,mode="line",Nsteps=1,firststep = 0,laststep = None,cutoff="all",nCores = None):#Positions or velocities of the snapshots
    #firststep, firststep+Nsteps, ... before laststep (default : the end ; cutoff : only the first cutoff snapshots of the file), of the key
    #xred, xcart, absxcart (unwrapped), velocity, or everything (the four, 12 columns) : returns the header (Crystallization), an array of the values of
    #each snapshot (mode line : atom after atom ; lists : (snapshot, atom, column) ; chunks : column after column), the timestep, and the number of
    #snapshots from firststep to laststep. One pass in C (nCores is not used, kept for the callers)
    t = time.time()
    if key not in COLUMNS:
        print("Parameter < ",key," > not recognized")
        sys.exit()
    if mode not in ("line","lists","chunks"):
        print("Parameter < ",mode," > not recognized")
        sys.exit()
    MyCrystal,TimeStep = Crystallization(UMDfile)
    nsnap = count_snapshots(UMDfile,MyCrystal.natom)
    if cutoff != "all":
        nsnap = min(nsnap,cutoff)
    first = min(max(0,firststep),nsnap)
    last = nsnap if laststep is None else min(max(laststep,first),nsnap)
    col0,ncol = COLUMNS[key]
    print('Extracting the',key,'values of the snapshots',first,'to',last-1,'every',Nsteps,'from the file',UMDfile)
    values = read_atoms(UMDfile,MyCrystal.natom,first,last,Nsteps,col0,ncol)
    if mode == "line":
        values = values.reshape(len(values),-1)
    elif mode == "chunks":
        values = values.transpose(0,2,1).reshape(len(values),-1)
    print(len(values),'snapshots read in',round(time.time()-t,2),'s')
    return MyCrystal, values, TimeStep, last-first

def read_cells(UMDfile,nsnap,Nsteps=1,firststep=0):#Lattice vectors (rows a, b, c) of the nsnap snapshots read by read_values with the same Nsteps and
    #firststep : the cell of each snapshot (NPT), from its rprimd lines, else its acell
    MyCrystal,TimeStep = Crystallization(UMDfile)
    values, cells = read_atoms(UMDfile,MyCrystal.natom,firststep,firststep+Nsteps*nsnap,Nsteps,0,0,cells=True)
    if np.isnan(cells).any():
        print('ERROR : snapshots of',UMDfile,'without rprimd or acell lines')
        sys.exit()
    return cells

def index_snapshots(UMDfile,natom):#In one pass in C : the byte offset of every complete snapshot (int64 array, for read_atoms_at) and its
    #lattice vectors (array snapshot x 3 x 3 : rprimd, else acell, else NaN)
    guess = os.path.getsize(real_path(UMDfile))//(10*max(1,natom))+1           #an atom line has at least 10 characters : more than the snapshots
    while True:
        offsets = np.empty(guess,dtype=np.int64)
        cells = np.empty((guess,3,3))
        nsnap = read_lib.umd_index(os.fsencode(real_path(UMDfile)),natom,guess,offsets.ctypes.data,cells.ctypes.data)
        if nsnap < 0:
            print('Cannot open',UMDfile)
            sys.exit()
        if nsnap <= guess:
            return offsets[:nsnap], cells[:nsnap]
        guess = nsnap

def read_atoms_at(UMDfile,offset,natom,nsnap,sampling,col0,ncol,cells=False):#As read_atoms, the nsnap snapshots 0, sampling, ... counted from the
    #snapshot at the byte offset (index_snapshots) : a worker reads its own snapshots, without reading the file from its beginning
    values = np.empty((nsnap,natom,ncol))
    cellvalues = np.empty((nsnap,3,3)) if cells else None
    nread = read_lib.umd_read_at(os.fsencode(real_path(UMDfile)),int(offset),natom,0,(nsnap-1)*sampling+1,sampling,col0,ncol,values.ctypes.data,cellvalues.ctypes.data if cells else None)
    if nread == -1:
        print('Cannot open',UMDfile)
        sys.exit()
    if nread < -1:
        print('ERROR : an atom line of a snapshot of',UMDfile,'has fewer than',col0+ncol,'numbers, or a value that is not a number')
        sys.exit()
    if nread != nsnap:
        print('ERROR :',nread,'snapshots read in',UMDfile,'instead of',nsnap)
        sys.exit()
    return (values, cellvalues) if cells else values

BATCH_BYTES = 64*2**20          #size of the input of a batch of snapshots given to a worker (bytes of the file)

def batch_ranges(nitems,bytes_per_item,nworkers=None,target=BATCH_BYTES):#Consecutive ranges [start, stop) of the nitems snapshots, one per task of
    #ordered_map : as many snapshots as fit in target bytes (one when a snapshot is larger : big systems), and at most nitems/(4 nworkers), so that
    #every worker gets several tasks (a slow one does not hold the others back)
    nworkers = nworkers or os.cpu_count() or 1
    size = max(1,min(int(target//max(1,bytes_per_item)),-(-nitems//(4*nworkers))))
    return [(start,min(start+size,nitems)) for start in range(0,nitems,size)]

def ordered_map(func,tasks,nworkers=None,ahead=2):#func(task) of every task in worker processes, the results yielded in the order of the tasks,
    #with at most ahead tasks per worker submitted at a time : the memory holds a few batches, whatever the length of the run, and the results
    #can be written as they come. One worker : in this process, without a pool
    nworkers = nworkers or os.cpu_count() or 1
    if nworkers == 1:
        for task in tasks:
            yield func(task)
        return
    tasks = iter(tasks)
    with concurrent.futures.ProcessPoolExecutor(max_workers=nworkers) as executor:
        pending = collections.deque(executor.submit(func,task) for task in itertools.islice(tasks,ahead*nworkers))
        while pending:
            result = pending.popleft().result()
            for task in itertools.islice(tasks,1):
                pending.append(executor.submit(func,task))
            yield result

def read_snapshots(UMDfile,natom,first=0,sampling=1,fields=None,atoms=True):#Line by line, any file size : yields (snapshot, fields, atoms) for every
    #snapshot ; fields = {name : list of the numbers of its line} (the names of fields, default all), atoms = array natom x columns (reduced*3,
    #cartesian*3, unwrapped*3, velocity*3, force*3, charge, magnetization) of every sampling-th snapshot from first on, None for the others
    with open(real_path(UMDfile),'r') as f:
        values = None
        isnap = -1
        for line in f:
            word = line.split(' ',1)[0].strip()
            if word == 'timestep':
                isnap += 1
                values = {}
            if values is None:
                continue
            if word == 'atoms:':
                block = [next(f) for _ in range(natom)]
                array = None
                if atoms and isnap >= first and (isnap-first) % sampling == 0:
                    array = np.loadtxt(block,comments=None,ndmin=2)#numpy's C parser : 1.7x faster than float() of the words, same values
                yield isnap, values, array
                values = None
            elif word and (fields is None or word in fields):
                numbers = []
                for x in line.split()[1:]:
                    try:
                        numbers.append(float(x))
                    except ValueError:
                        break
                values[word] = numbers


def cell_of(fields):#Lattice vectors (rows a, b, c, A) from the rprimd lines of a snapshot read by read_snapshots, else from acell (orthogonal), else None
    if all(k in fields for k in ('rprimd_a','rprimd_b','rprimd_c')):
        return np.array([fields['rprimd_a'][:3],fields['rprimd_b'][:3],fields['rprimd_c'][:3]])
    if len(fields.get('acell',[])) >= 3:
        return np.diag(fields['acell'][:3])
    return None


def xyz_frame(symbols,xcart,cell=None,info='',columns=()):#One frame of an extended XYZ file (plain XYZ readers see symbol x y z) : the number of atoms,
    #the comment line (Lattice of the cell, Properties of the columns, pbc, then info, words key=value), one line per atom : symbol, position (A),
    #then the columns, a list of (name, array natom x k)
    props = 'species:S:1:pos:R:3' + ''.join(':'+name+':R:'+str(np.shape(c)[1]) for name,c in columns)
    comment = 'Properties=' + props
    if cell is not None:
        comment = 'Lattice="' + ' '.join('%.8f' % x for x in np.ravel(cell)) + '" ' + comment + ' pbc="T T T"'
    if info:
        comment += ' ' + info
    lines = [str(len(symbols)),comment]
    data = np.hstack([np.asarray(xcart,dtype=float)]+[np.asarray(c,dtype=float) for name,c in columns])
    for el,row in zip(symbols,data):
        lines.append(el+' '+' '.join('%.6f' % x for x in row))
    return '\n'.join(lines)+'\n'

def read_bonds(BondFile,centEls,adjEls,Nsteps=1,nCores = None):#Bonds of every Nsteps-th snapshot of a bonding file, between the central and adjacent elements
    
    MyCrystal,TimeStep = Crystallization(BondFile)

    if centEls == ['all']:
        centEls = MyCrystal.elements
    if adjEls == ['all']:
        adjEls = MyCrystal.elements

    CentElWitness = [False for _ in range(len(centEls))]
    AdjElWitness = [False for _ in range(len(adjEls))]

        
    AdjacentElements = []
    CentralElements = []


    for i in range(len(MyCrystal.elements)):
        el = MyCrystal.elements[i]
        trueEl = ""
        for ch in el :
            if not ch.isdigit():
                trueEl+=ch
        if trueEl in centEls :
            CentralElements.append(el)
            CentElWitness[centEls.index(trueEl)]=True

        elif el in centEls :
            CentralElements.append(el)
            CentElWitness[centEls.index(el)]=True

        if trueEl in adjEls:
            AdjacentElements.append(el)
            AdjElWitness[adjEls.index(trueEl)]=True
        elif el in adjEls:
            AdjacentElements.append(el)
            AdjElWitness[adjEls.index(el)]=True
            
    CentIndexes = []
    AdjIndexes = []
    
    for el in CentralElements :
        indCent = MyCrystal.elements.index(el)
        CentMin = sum(MyCrystal.types[:indCent])
        CentMax = CentMin + MyCrystal.types[indCent] -1
        CentIndexes+=[CentMin,CentMax]
        

    for el in AdjacentElements :
        indAdj = MyCrystal.elements.index(el)
        AdjMin = sum(MyCrystal.types[:indAdj])
        AdjMax = AdjMin + MyCrystal.types[indAdj] -1
        AdjIndexes+=[AdjMin,AdjMax]
        
   
#    if centEls == ["all"]:
#        CentIndexes = [0,MyCrystal.natom-1]
#        CentElWitness = [True]
#    if adjEls == ["all"]:
#        AdjIndexes = [0,MyCrystal.natom-1]
#        AdjElWitness = [True]
        
    noAt = []
    for wit in range(len(CentElWitness)) :
        if CentElWitness[wit] == False :
            noAt.append(centEls[wit])

    for wit in range(len(AdjElWitness)) :
        if AdjElWitness[wit] == False :
            noAt.append(adjEls[wit])

    if noAt != []:
        if len(noAt) ==1 :
            print("ERROR : element ",noAt[0]," not present in simulation")
        else :
            print("ERROR : elements ",noAt," not presents in simulation")
        return -1,noAt,0,[0,0],0
        

#    print(CentMin,CentMax,AdjMin,AdjMax,indCent,indAdj)

    OctIndexes = Octets_from_File(BondFile,"step",MyCrystal.natom)

    OctTop = OctIndexes[0:-1:Nsteps]                                   #beginning of the snapshots 0, Nsteps, 2 Nsteps, ...
    OctBot = OctIndexes[1::Nsteps]                                      #and their end

    print("Extracting bonds from file ",BondFile)
    
    #batches of snapshots, sized from their bytes in the file (ordered_map, batch_ranges)
    ranges = batch_ranges(len(OctTop),(OctIndexes[-1]-OctIndexes[0])/max(1,len(OctIndexes)-1),nCores)
    worker = partial(read_bonds_batch,CentIndexes=CentIndexes,AdjIndexes=AdjIndexes,File=BondFile,natom=MyCrystal.natom)
    Data = [D for batch in ordered_map(worker,[list(zip(OctTop[a:b],OctBot[a:b])) for a,b in ranges],nCores) for D in batch]
    Bonds = [D[0] for D in Data]
    BondsIndexes = [D[1] for D in Data]
    return CentIndexes, AdjIndexes, MyCrystal, [Bonds, BondsIndexes], TimeStep*Nsteps#TimeStep*Nsteps : time between two snapshots used

def read_stresses_4visc(UMDfile):#The header (Crystallization), one Lattice per snapshot (stress, temperature, rprimd, cellvolume) and the timestep
    MyCrystal,TimeStep = Crystallization(UMDfile)
    AllSnapshots = []
    for isnap,fields,atoms in read_snapshots(UMDfile,MyCrystal.natom,fields={'timestep','StressTensor','Temperature','acell','rprimd_a','rprimd_b','rprimd_c'},atoms=False):
        SnapshotCrystal = cr.Lattice()
        TimeStep = fields['timestep'][0]
        if 'StressTensor' in fields:
            SnapshotCrystal.stress = fields['StressTensor'][0:6]
        if 'Temperature' in fields:
            SnapshotCrystal.temperature = fields['Temperature'][0]
        cell = cell_of(fields)
        if cell is not None:
            SnapshotCrystal.rprimd = cell.tolist()
        SnapshotCrystal.cellvolume = SnapshotCrystal.makevolume()
        AllSnapshots.append(SnapshotCrystal)
    return MyCrystal, AllSnapshots, TimeStep

_headerdone = False

def page_buttons(fig,npages,show,prev_rect,next_rect,last=True):#Buttons of the windows of the package, so the user knows when it is done : one page,
    #a Done button that closes the window ; several pages (drawn by show(k), the first one already drawn by the caller), Previous and Next, Next
    #reading Done on the last page and closing the window there (one pass, no wrap-around ; Previous on the first page stays). last=False : the
    #window is one of several shown one after the other (vibrations_umd.py -v without -f), its single button reads Next. Returns the state {'k': page}
    import matplotlib.pyplot as plt
    from matplotlib.widgets import Button
    state = {'k':0}
    finish = 'Done' if last else 'Next'
    bnext = Button(fig.add_axes(next_rect),finish if npages < 2 else 'Next')
    bprev = Button(fig.add_axes(prev_rect),'Previous') if npages > 1 else None
    def step(delta):
        k = state['k']+delta
        if k >= npages:
            plt.close(fig)
            return
        state['k'] = max(0,k)
        show(state['k'])
        bnext.label.set_text(finish if state['k'] == npages-1 else 'Next')
        fig.canvas.draw_idle()
    bnext.on_clicked(lambda event: step(1))
    if bprev is not None:
        bprev.on_clicked(lambda event: step(-1))
    fig._umd_buttons = tuple(b for b in (bprev,bnext) if b is not None)   #kept alive, otherwise garbage-collected and unresponsive
    return state


def headerumd():#once per run, also when a script runs on several files (-f all)
    global _headerdone
    if _headerdone:
        return
    _headerdone = True
    print ('\n * * * * * ')
    print ('    UMD package for analyzing Molecular Dynamics simulations, version 3.5.10')
    print ('distributed under GNU General Public License 3 and CeCILL v2')
    print ('https://github.com/rcaracas/MAGMATOMIX-UMD_package')
    print ('please cite as: Caracas, R. et al. Analyzing Melts and Fluids from Ab Initio Molecular Dynamics Simulations')
    print ('    with the UMD Package. J. Vis. Exp. (175), e61534, doi:10.3791/61534 (2021)')
    print (' ')

def missing_umd(name):#The message of the scripts when their UMD file -f is not given or does not exist
    print(('no UMD file' if not name else 'the UMD file '+name+' does not exist')+' : give it with -f <file> (also <file>.gz), or -f all for every *.umd.dat (and .umd.dat.gz) file of the folder')

def run_on_all(argv,main,paired={},single=()):#-f all : main is run once for each *.umd.dat file of the current folder, with -f <file>.
    #paired : options taken for each file from its base, e.g. {'-b':'.bonding.dat'} ; single : options that cannot be given then (one output
    #name, e.g. -o). A file that fails (the scripts stop with sys.exit) does not stop the others. Returns False without -f all.
    args = list(argv)
    if '-fall' in args:
        args[args.index('-fall'):args.index('-fall')+1] = ['-f','all']
    if '-f' not in args or args.index('-f')+1 >= len(args) or args[args.index('-f')+1] != 'all' or '-h' in args:
        return False
    for opt in list(paired)+list(single):
        if opt in args:
            print('with -f all,',opt,'cannot be given'+(' : each file takes <base>'+paired[opt] if opt in paired else ' : it would be the same for all the files'))
            sys.exit(2)
    files = umd_files()
    if not files:
        print('no *.umd.dat (or .umd.dat.gz) file in the current folder')
        sys.exit()
    k = args.index('-f')
    stopped = []
    for i, f in enumerate(files):
        base = f[:-11] if f.endswith('.gz') else f[:-8]
        print('\n========== '+f+'  ('+str(i+1)+'/'+str(len(files))+')')
        try:
            main(args[:k+1]+[f]+args[k+2:]+[x for opt,suffix in paired.items() for x in (opt,base+suffix)])
        except SystemExit as e:#the end of a script, or an error for this file : the next file
            if e.code not in (None,0):
                stopped.append(f)
        except Exception as e:#a crash on this file does not stop the others
            print('\nERROR on',f,':',type(e).__name__,e)
            stopped.append(f)
        finish_outputs(f not in stopped)
        release_inputs()                                                #the temporary file of a .gz, before the next file
    print('\n========== '+str(len(files))+' UMD files : '+', '.join(files)+((' ; stopped with an error : '+', '.join(stopped)) if stopped else ''))
    return True

def former_outputs(folder,pattern):#The files of folder whose whole name matches the regular expression pattern (the names of the outputs of a script)
    return [os.path.join(folder,f) for f in sorted(os.listdir(folder or os.curdir)) if re.fullmatch(pattern,f)]

#The outputs of the scripts of the package, used by umd_clean.py : regular expressions of the whole file names. RUN_OUTPUTS follow the
#base <base> of a UMD file <base>.umd.dat of the same folder ; FOLDER_OUTPUTS are written once per folder. The UMD files themselves (parsers,
#build_umd.py, --extract, repair_umd.py) are never outputs here. Keep this list in step with the scripts.
SELECTION = r'(?:\.(?:all|(?:[A-Z][a-z]?)+)-(?:all|(?:[A-Z][a-z]?)+))?'          #gofr_umd.py -c/-a : <base>.<central>-<adjacent>
RUN_OUTPUTS = [r'\.check\.dat', r'\.overlap\.dat',                                                        #check_umd.py
               SELECTION+r'\.gofr\.dat',                                                                  #gofr_umd.py
               SELECTION+r'\.(?:maximum_bonds|average_bonds|coordinations)\.inp', SELECTION+r'\.gofr\.[A-Z][a-z]?-[A-Z][a-z]?\.png',#analyze_gofr.py
               r'\.bonding\.dat',                                                                         #bonding_umd.py
               r'\.r\d+\.(?:popul|stat|step)\.dat', r'\.angles\.dat', r'\.bondslives\.dat',               #speciation_and_angles.py
               r'\.[A-Z][A-Za-z0-9]*\.rot(?:\.(?:pair|shell|time|map|2pt))?\.dat',                             #rotations_umd.py : <base>.<unit>
               r'\.[A-Z][A-Za-z0-9]*\.msrd(?:\.time\.dat|\.dat|\.pdf)',                                               #msrd_umd.py : <base>.<unit>
               r'\.comp\.\d+x\d+x\d+(?:\.(?:dist|density|voids|time|subcells|cell\d+_\d+_\d+|subcell_\d+_\d+_\d+))?\.dat',#composition_umd.py before its folder (2026-11-14, never released)
               r'\.r\d+\.(?:liquid|vapor)\.(?:popul|stat)\.dat',                                           #exchange_umd.py -P (formerly liquid_and_vapor_speciation.py)
               r'\.r\d+(?:\.(?:liquid|vapor))?(?:\.(?:liquid|vapor))?\.lifetimes\.pdf',                    #lifetimes.py
               r'\.r\d+(?:\.(?:liquid|vapor))?__[A-Za-z0-9_]+\.msd\.dat',                                   #msd_clusters_umd.py
               r'\.msd\.dat', r'\.msd\.blocks\.dat', r'\.diffusion\.dat', r'\.diffusion\.tensor\.dat',       #msd_umd.py
               r'\.stress\.scf\.dat', r'\.visc\.dat',                                                      #viscosity_umd.py
               r'\.vels\.scf\.dat', r'\.vibr\.dat', r'\.vibr\.axes\.dat', r'\.vibr\.err\.dat', r'\.vacf\.diffusion\.dat',#vibrations_umd.py
               r'\.vdos\.thermo\.dat', r'\.2pt\.dat',                                                      #vdos_thermo.py
               r'(?:\.\d+)?\.xyz', r'(?:\.\d+)?\.lammpstrj', r'\._\d+_\.POSCAR\.vasp', r'\._\d+_\.lammps\.data']#umd2out.py
DEEPMD_FILES = [r'type\.raw', r'type_map\.raw', r'set\.\d{3}/(?:box|coord|energy|force|virial)\.npy']
COMP_FILES = [r'(?:summary|dist|density|voids|time|fluctuations|episodes|exchange|exchange_atoms|fluxes|regions|subcells)\.dat', r'subcell_\d+_\d+_\d+\.dat']
EXCHANGE_FILES = [r'(?:summary|stays|atoms|fluxes|states|interface|paths|gas|pressure|molecules)\.dat']   #exchange_umd.py
SITES_FILES = [r'(?:summary|shells|sites|stays|jumps|persistence|periods|around_jumps)\.dat', r'sites\.pdf']       #sites_umd.py
RUN_FOLDERS = [(r'(?:\.\d+)?\.deepmd',DEEPMD_FILES),                             #umd2out.py : <base>.deepmd and the files it writes inside
               (r'\.comp\.\d+x\d+x\d+',COMP_FILES),                                 #composition_umd.py : <base>.comp.<grid>
               (r'\.exchange(?:\.clusters|\.(?:[A-Z][a-z]?)+)?',EXCHANGE_FILES),   #exchange_umd.py : <base>.exchange, .clusters, .<elements of A> (-c)
               (r'\.sites\.(?:bond|atom|void)\.(?:[A-Z][a-z]?)+(?:-(?:[A-Z][a-z]?)+)?',SITES_FILES)]   #sites_umd.py : <base>.sites.<kind>.<mobile>-<trap>
FOLDER_OUTPUTS = [r'gofrs_summary\.txt',                                   #analyze_gofr.py
                  r'diffusivities\.txt', r'diffusivities_clusters\.txt',  #analyze_msd.py, analyze_msd_clusters.py
                  r'fullthermo\.dat',                                      #averages.py -a
                  r'thermo_integration\.(?:dat|pdf)',                      #thermo_integration_umd.py
                  r'lifetimes\.merged(?:\.(?:liquid|vapor))?\.pdf',        #lifetimes.py -m (default name)
                  r'.*all\.-t.*\.-L.*\.-R\d+\.-C=.*\.dat',                 #stat-concentrate.py
                  r'umd_workflow\.log', r'umd_workflow\.done', r'umd_workflow\.summary\.dat']#umd_workflow.py

def umd_outputs(folder):#The outputs of the package in folder (paths relative to it), from the UMD files there : never a UMD file, never a file
    names = sorted(os.listdir(folder or os.curdir))                      #whose name is not that of an output
    bases = [n[:-8] for n in names if n.endswith('.umd.dat')]+[n[:-11] for n in names if n.endswith('.umd.dat.gz') and n[:-3] not in names]
    builds = [b for b in bases if re.fullmatch(r'.*\.build\d+',b)]     #build_umd.py writes <base>.build<k>.xyz with its UMD file : kept with it
    found = []
    for n in names:
        path = os.path.join(folder,n)
        if n.endswith('.umd.dat') or n.endswith('.umd.dat.gz') or n in [b+'.xyz' for b in builds]:
            continue
        if os.path.isdir(path) and not os.path.islink(path):
            inside = [files for pattern, files in RUN_FOLDERS if any(re.fullmatch(re.escape(b)+pattern,n) for b in bases)]
            if inside:#only the files the script writes there : anything else in the folder is kept
                for sub, dirs, files in os.walk(path):
                    for f in sorted(files):
                        rel = os.path.relpath(os.path.join(sub,f),path).replace(os.sep,'/')
                        if any(re.fullmatch(pattern,rel) for pattern in inside[0]):
                            found.append(os.path.join(n,rel))
        elif any(re.fullmatch(pattern,n) for pattern in FOLDER_OUTPUTS) or \
             any(re.fullmatch(re.escape(b)+pattern,n) for b in bases for pattern in RUN_OUTPUTS):
            found.append(n)
    return found

_former = []        #outputs of a former run (path, modification time) and folders to remove when left empty, pending until the end of the run
_failed = False     #an exception stopped the script
_stopped = False    #the script ended through sys.exit after it had recorded its former outputs
_hooked = None      #sys.exit as it was before the first call of remove_former_outputs

def _note_failure(kind,value,trace):
    global _failed
    _failed = True
    sys.__excepthook__(kind,value,trace)

def _note_exit(code=None):#sys.exit, once a script has recorded its former outputs : the script stops before its end (an option or a file it
    #cannot use, after its message ; the process killed while it reads a compressed run), which is no exception : noted, as _note_failure does
    global _stopped
    _stopped = True
    _hooked(code)

def remove_former_outputs(paths,folders=()):#Rule of the package : the outputs of the former run of a script that its new run does not write
    #again are removed, so that none is left stale (e.g. when the new run writes fewer files) ; only these named files, never anything else.
    #They are removed at the end of the run, and only those not written again : a file written again is overwritten in place, never deleted
    #and created anew under the same name, which sync clients (Proton Drive, iCloud, OneDrive) turn into "name 2" copies and lost originals.
    #When the run stops before its end, on an exception or through sys.exit (the scripts stop that way, after a message, on an option or a
    #file they cannot use), the former outputs are kept : a script can therefore call this before its checks. A script that ends through
    #sys.exit after a complete run must call finish_outputs() first. folders : removed at the end when left empty.
    global _hooked
    if _hooked is None:
        _hooked = sys.exit
        atexit.register(finish_outputs)
        sys.excepthook = _note_failure
        sys.exit = _note_exit
    for path in paths:
        if os.path.lexists(path) and not os.path.isdir(path):
            _former.append((path,os.lstat(path).st_mtime_ns))
    _former.extend((d,None) for d in folders)

def finish_outputs(ok=True):#End of a run (at the exit, or of each file of -f all) : removes the former outputs not written again, unless it
    #failed (an exception) or stopped (sys.exit)
    global _stopped
    failed = not ok or _failed
    ok = not failed and not _stopped
    for path, mtime in _former:
        if mtime is None:
            if ok and os.path.isdir(path) and not os.listdir(path):
                os.rmdir(path)
        elif ok and os.path.lexists(path) and os.lstat(path).st_mtime_ns == mtime:
            os.remove(path)
            print('former output removed (not written by this run) : ',path)
    if not ok and any(mtime is not None and os.path.lexists(path) and os.lstat(path).st_mtime_ns == mtime for path, mtime in _former):
        print(('stopped with an error' if failed else 'stopped before its end')+' : the outputs of the former run not written again are kept')
    del _former[:]
    _stopped = False                                                    #-f all : the next file

def write_poscar(filename,title,cell,elements,counts,xred,vels=None):#VASP5 POSCAR : cell (rows a, b, c, A), the atoms grouped by element (counts[k] atoms
    #of elements[k], in this order), direct coordinates, and Cartesian velocities (A/fs) if given ; the only POSCAR writer of the package
    with open(filename,'w') as ff:
        ff.write(title+'\n')
        ff.write('  1.0\n')
        for vec in cell:
            ff.write('  {:.10f}  {:.10f}  {:.10f}\n'.format(*vec))
        ff.write('  '+'  '.join(elements)+'\n')
        ff.write('  '+'  '.join(str(n) for n in counts)+'\n')
        ff.write('Direct\n')
        for x in xred:
            ff.write('  {:.10f}  {:.10f}  {:.10f}\n'.format(*x))
        if vels is not None:
            ff.write('Cartesian\n')
            for v in vels:
                ff.write('  {:.10e}  {:.10e}  {:.10e}\n'.format(*v))


def read_poscar(filename):#VASP5 POSCAR/CONTCAR (element line), reduced or Cartesian coordinates, optional selective dynamics and Cartesian velocities ;
    #returns the title, the cell (rows a, b, c, A), the element of each atom, the reduced coordinates and the velocities (A/fs ; None if absent)
    with open(filename,'r') as ff:
        lines = ff.readlines()
    scale = float(lines[1].split()[0])
    if scale < 0.0:
        print('Negative (volume-based) scaling factors in POSCAR files are not supported.')
        sys.exit()
    cell = np.array([[float(x) for x in lines[2+ii].split()[0:3]] for ii in range(3)])*scale
    elements = lines[5].split()
    if all(x.lstrip('-').isdigit() for x in elements):
        print('The POSCAR file',filename,'has no element-symbols line (VASP4 format). Please use a VASP5-style POSCAR, such as the ones exported by VESTA.')
        sys.exit()
    counts = [int(x) for x in lines[6].split()]
    natom = sum(counts)
    lineno = 7
    if lines[lineno].strip()[0] in 'sS':                                #selective dynamics
        lineno += 1
    mode = lines[lineno].strip()[0]
    coords = np.array([[float(x) for x in lines[lineno+1+ii].split()[0:3]] for ii in range(natom)])
    xred = coords if mode in 'dD' else (coords*scale) @ np.linalg.inv(cell)
    vels = None
    rest = lines[lineno+1+natom:]
    if len(rest) > natom:                                               #velocity block : a mode line (blank, Cartesian or Direct), then one line per atom
        if rest[0].strip()[:1] in ('d','D'):
            print('WARNING : velocities in direct coordinates in',filename,'are not read')
        else:
            try:
                vels = np.array([[float(x) for x in rest[1+ii].split()[0:3]] for ii in range(natom)])
            except (ValueError,IndexError):
                vels = None
    symbols = [el for el,n in zip(elements,counts) for _ in range(n)]
    return lines[0].strip(), cell, symbols, xred, vels


def print_header(FileName,MyCrystal,origin=None):#Appends the header of a UMD file to FileName.umd.dat ; origin : the line 'origin <origin>' at the end of
    #the header, the code that produced the run (every reader skips the header lines it does not know ; not the first line, which old readers take as
    #natom, and no field name in it, as averages.py greps the fields)
    string = 'natom ' + str(MyCrystal.natom) + '\n'
    string += 'ntypat ' + str(MyCrystal.ntypat) + '\n'
    string += 'no.of.electrons ' + str(MyCrystal.noelectrons) + '\n'
    string += 'types ' + ''.join(str(MyCrystal.types[ii]) + ' ' for ii in range(MyCrystal.ntypat)) + '\n'
    string += 'elements ' + ''.join(str(MyCrystal.elements[ii]) + ' ' for ii in range(MyCrystal.ntypat)) + '\n'
    string += 'masses ' + ''.join(str(MyCrystal.masses[ii]) + ' ' for ii in range(MyCrystal.ntypat)) + '\n'
    string += 'Zelectrons ' + ''.join(str(MyCrystal.zelec[ii]) + ' ' for ii in range(MyCrystal.ntypat)) + '\n'
    string += 'typat ' + ''.join(str(MyCrystal.typat[ii]) + ' ' for ii in range(MyCrystal.natom)) + '\n\n'
    string += 'lambda_ThermoInt ' + str(MyCrystal.lambda_ThermoInt) + '\n'
    if origin:
        string += 'origin ' + origin + '\n'
    string += '\n'
    with open(FileName + '.umd.dat','a') as nf:
        nf.write(string)

def print_snapshots(FileName,MyCrystal,TimeStep,CurrentTime,diffcoords):#Appends a snapshot to FileName.umd.dat : the fields of MyCrystal, and per atom
    #xred, xcart, the unwrapped positions diffcoords, velocities, forces (str(round(x,5))), charge, magnetization
    lines = ['timestep ' + str(TimeStep) + ' fs\n' + 'time ' + str(CurrentTime) + ' fs\n',
             'InternalEnergy ' + str(round(MyCrystal.internalenergy,6)) + ' eV\n',
             'TotalElectronicEnergy ' + str(round(MyCrystal.toten, 6)) + ' eV\n',                  #needed for thermo int
             'ElectronicEntropy ' + str(round(MyCrystal.electronicentropy,6)) + ' eV\n',
             'KineticEnergyIons ' + str(round(MyCrystal.kineticenergy,6)) + ' eV\n',
             'EnergyWithDrift ' + str(round(MyCrystal.energywithdrift,6)) + ' eV\n',
             'Enthalpy ' + str(round(MyCrystal.enthalpy,6)) + ' eV\n',
             'Magnetization ' + str(round(MyCrystal.magnetization,6)) + ' Magneton-Bohr\n',
             'Temperature ' + str(round(MyCrystal.temperature,1)) + ' K\n',
             'Pressure ' + str(round(MyCrystal.pressure,4)) + ' GPa\n',
             'Density ' + str(round(MyCrystal.density,3)) + ' g.cm-3\n',
             'StressTensor ' + ''.join(str(round(MyCrystal.stress[ii],4)) + ' ' for ii in range(6)) + ' GPa\n',
             'acell ' + str(MyCrystal.acell[0]) + ' ' + str(MyCrystal.acell[1]) + ' ' + str(MyCrystal.acell[2]) + ' A\n']
    for ii,name in enumerate(('a','b','c')):
        lines.append('rprim_' + name + ' ' + '  '.join(str(MyCrystal.rprimd[ii][jj]/MyCrystal.acell[ii]) for jj in range(3)) + '\n')
    for ii,name in enumerate(('a','b','c')):
        lines.append('rprimd_' + name + ' ' + '  '.join(str(MyCrystal.rprimd[ii][jj]) for jj in range(3)) + ' A\n')
    lines.append('atoms: reduced*3 cartesian*3(A) abs.diff.*3(A) velocity*3(A/fs) force*3(eV/A) charge(no.elec) magnetization(magneton-Bohr) \n')
    for iatom in range(MyCrystal.natom):
        atom = MyCrystal.atoms[iatom]
        lines.append(' '.join([str(round(x,5)) for x in (atom.xred[0],atom.xred[1],atom.xred[2],atom.xcart[0],atom.xcart[1],atom.xcart[2],
                                                          diffcoords[iatom][0],diffcoords[iatom][1],diffcoords[iatom][2],atom.vels[0],atom.vels[1],atom.vels[2],
                                                          atom.forces[0],atom.forces[1],atom.forces[2])]+[str(atom.charge),str(atom.magnet)]) + '\n')
    lines.append('\n')
    with open(FileName + '.umd.dat','a') as nf:
        nf.write(''.join(lines))
    return(CurrentTime,TimeStep)

def copyhead(Target,File,Nsteps,first=0):#Writes to Target the lines of File before its first "atoms:" line (header and fields of the first snapshot), the
    #timestep multiplied by Nsteps, and when first > 0 a line first_snapshot (the snapshot of File where the snapshots of Target start)
    with open(real_path(File),"r") as ff, open(Target,"w") as fa:
        for line in ff:
            l = line.split()
            if len(l)>0 :
                if l[0] == "timestep":
                    line = l[0] +" "+ str(float(l[1])*Nsteps) + " "+ l[2] +"\n"
                if l[0] == "atoms:":
                    break
            fa.write(line)
        if first:
            fa.write('first_snapshot '+str(first)+' : the snapshots of this file start at this snapshot of the UMD file\n')
