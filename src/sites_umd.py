#!/usr/bin/env python3
###
#AUTHORS: RAZVAN CARACAS
###
#Interstitial atoms in a solid : the sites that they visit, how long they stay there, how they jump, and how a trap (an impurity, e.g. N in diamond)
#holds them. The other atoms form the lattice, which vibrates but does not diffuse.
#   1. the lattice : the mean position of every atom that is not mobile, in reduced coordinates, the drift of the whole crystal taken out at each
#      snapshot (circular mean, any drift). Atoms whose mean position changes between the first and the last third of the run have moved to another
#      place : the analysis has no meaning when the lattice diffuses (a melt), and the script stops.
#   2. the sites, built once on the mean lattice, each one defined by the lattice atoms around it (its vertices) :
#        bond   the middle of two first neighbours (H in diamond, silicon, ice)
#        atom   one lattice atom (H bonded to an O of an oxide)
#        void   the holes between the atoms : centres of the empty spheres (Delaunay tessellation), tetrahedral with 4 vertices, octahedral with 6
#               (H, C, He in metals)
#      At each snapshot the centre of a site is the mean of its vertices : the sites follow the vibrations and the relaxation of the lattice around the
#      atom, which is in the site of nearest centre. (For a bond the smallest d_i + d_j is not used : it disfavours the stretched bond that holds an atom,
#      gives 5 times more false changes of site and finds the jumps 20 fs late, for H in diamond at 3000 K.)
#   3. the jumps : an atom on its way, or vibrating across the border of two sites, changes its nearest site many times. A site counts only when the
#      atom stays there without interruption for a shortest time (-d, default two periods of its vibration, from its forces) ; the time spent between
#      two such stays belongs to the former one. persistence.dat gives the number of jumps against this time : choose it on the plateau.
#   4. the trap (-t) : shell 0 holds the sites that have a trap atom as vertex (or the sites nearest to it, when the trap is not among the atoms that
#      make the sites), shell n+1 the neighbours of shell n (bond, void : sites that share a vertex ; atom : first neighbours). Per shell, the
#      occupation per site p and the free energy -kT ln(p_shell/p_free) ; residence time in the trap = time in the trap / number of escapes, which
#      is right also for the stays cut by the beginning and the end of the run ; the error follows from the number of events (relative error
#      1/sqrt(n)), which limits these values, and not the number of snapshots.
#   5. the coupling of the lattice and the atom (three-body correlation) : the size of a site (length of the bond, or mean distance centre - vertices)
#      with and without the atom ; in the trap, whether the site that holds the atom is the largest of the sites of the trap atom (fraction, and
#      mutual information in bits), and the size of the old and of the new site around the jumps from one to the other : which one moves first.
#Any cell, and cells changing at every snapshot (NPT). One pass to average the lattice (at most NLATTICE snapshots), one for the sites, by batches.

import sys, getopt, os.path, time
from functools import partial
import numpy as np
from scipy.spatial import cKDTree, Delaunay
import umd_processes_fast as umdpf
from vibrations_umd import write_columns, mean_error, read_temperatures, AMU_A2FS2, KB

NLATTICE = 5000                 #largest number of snapshots used for the mean lattice
KNEAR = 12                      #sites (mean positions) among which the site of an atom is searched at each snapshot
SLIVER = 0.05                   #tetrahedra of the tessellation flatter than this (volume / R^3) have no reliable centre
MERGE = 0.15                    #void centres closer than this fraction of the first-neighbour distance are one hole ; same tolerance for its vertices
MOVED, MELTED = 0.5, 0.2        #an atom has left its place when it moves by this fraction of the neighbour distance ; stop above this fraction of atoms
PERIODS = 2.0                   #default of -d : shortest stay, in periods of the vibration
PLATEAU = 0.7                   #a warning when fewer than this fraction of the jumps are left with twice the shortest stay
DWELLS = (0.0,0.25,0.5,1.0,2.0,4.0,8.0)     #shortest stays of persistence.dat, in units of -d
NSIZES = 200                    #largest number of trap sites whose size is kept at every snapshot
CHUNK = 4000000                 #numbers handled at once
KINDS = ('bond','atom','void')
COLORS = ['#2a78d6','#eb6834','#1baf7a']
TEXT, MUTED, SURFACE, GRID = '#0b0b0b', '#52514e', '#fcfcfb', '#e4e3df'


def with_images(p,cell,margin):#The points p (reduced, in [0,1)) and their periodic images within margin (A) of the faces of the cell : Cartesian positions (the points
    #of the cell first, in their order), number of the point and lattice shift of each one
    heights = 1.0/np.linalg.norm(np.linalg.inv(cell),axis=0)                    #distances between the opposite faces
    m = margin/heights
    c = np.ceil(m).astype(int)
    grid = np.stack(np.meshgrid(*[np.arange(-k,k+1) for k in c],indexing='ij'),axis=-1).reshape(-1,3)
    grid = np.vstack([np.zeros((1,3),dtype=int),grid[grid.any(axis=1)]])
    points, atoms, shifts = [], [], []
    for s in grid:
        q = p+s
        ok = np.flatnonzero(((q >= -m) & (q < 1.0+m)).all(axis=1)) if s.any() else np.arange(len(p))
        points.append(q[ok])
        atoms.append(ok)
        shifts.append(np.tile(s.astype(np.int64),(len(ok),1)))
    return np.concatenate(points) @ cell, np.concatenate(atoms), np.concatenate(shifts)

def drift(x,ref):#Shift of the whole crystal at each snapshot (snapshot, 3) : circular mean of the displacements x - ref (snapshot, atom, 3), reduced
    return np.angle(np.exp(2j*np.pi*(x-ref)).mean(axis=1))/(2*np.pi)

def displacements(x,ref):#Displacements of the lattice atoms from their positions ref, by the nearest image, the drift taken out, and the drift
    d = drift(x,ref)
    u = x-ref-d[:,None]
    return u-np.round(u), d

def lattice_batch(task,umdfile,offsets,natom,frame,ref):#Sums of the displacements of the lattice atoms, and of their squares (A^2), over the snapshots of the task
    total, square, cellsum = 0.0, 0.0, 0.0
    for k in task:
        x, cell = umdpf.read_atoms_at(umdfile,offsets[k],natom,1,1,0,3,cells=True)
        u = displacements(x[:,frame],ref)[0][0]
        total = total+u
        square = square+((u @ cell[0])**2).sum(axis=1)
        cellsum = cellsum+cell[0]
    return len(task), total, square, cellsum

def first_shell(p,cell,blen):#First neighbours of the atoms p (reduced, mean lattice) : pairs i, j and lattice shift of j, each pair once, the distances, and
    #the limit used : blen, or the middle of the widest gap (ratio of successive distances) between the shortest distance and 1.8 times it
    volume = abs(np.linalg.det(cell))
    reach = blen or 3.0*(volume/len(p))**(1.0/3.0)
    q = p-np.floor(p)
    base = np.round(q-p).astype(np.int64)
    pts, atoms, shifts = with_images(q,cell,reach)
    pairs = cKDTree(pts[:len(p)]).sparse_distance_matrix(cKDTree(pts),reach,output_type='coo_matrix')
    i, k, d = pairs.row, pairs.col, pairs.data
    keep = d > 1.0e-6
    i, k, d = i[keep], k[keep], d[keep]
    if len(d) == 0:
        return None
    limit = blen
    if not blen:
        s = np.unique(np.round(d,4))
        s = s[s <= 1.8*s[0]] if (s > 1.8*s[0]).any() else s
        s = np.append(s,1.8*s[0])
        g = np.argmax(s[1:]/s[:-1])
        limit = 0.5*(s[g]+s[g+1])
    near = d < limit
    i, j, t, d = i[near], atoms[k[near]], shifts[k[near]], d[near]
    t = t+base[j]-base[i]                                                       #shift for the positions p themselves
    once = (i < j) | ((i == j) & ((t[:,0] > 0) | ((t[:,0] == 0) & ((t[:,1] > 0) | ((t[:,1] == 0) & (t[:,2] > 0))))))
    order = np.lexsort((t[once,2],t[once,1],t[once,0],j[once],i[once]))
    return i[once][order], j[once][order], t[once][order], d[once][order], limit

def voids(p,cell,d1):#The holes of the mean lattice : list of (atoms, shifts) and their radii. The tessellation of the atoms and of their images ; centres closer
    #than MERGE d1 are one hole ; its vertices are the atoms at its radius within the same tolerance
    tol = MERGE*d1
    q = p-np.floor(p)
    base = np.round(q-p).astype(np.int64)
    pts, atoms, shifts = with_images(q,cell,4.0*d1)
    simplices = Delaunay(pts).simplices
    a = pts[simplices[:,0]]
    m = pts[simplices[:,1:]]-a[:,None]
    vol = np.abs(np.linalg.det(m))/6.0
    ok = vol > 1.0e-9*d1**3
    m, a, vol = m[ok], a[ok], vol[ok]
    c = np.linalg.solve(2.0*m,(m**2).sum(axis=2)[:,:,None])[:,:,0]
    R = np.linalg.norm(c,axis=1)
    c = c+a
    red = c @ np.linalg.inv(cell)
    ok = (vol > SLIVER*R**3) & (R < 2.0*d1) & (red > -0.01).all(axis=1) & (red < 1.01).all(axis=1)
    c, R = c[ok], R[ok]
    tree = cKDTree(pts)
    sites, radii, seen = [], [], set()
    while len(c):
        near = np.linalg.norm(c-c[0],axis=1) < tol                              #the group of the first centre, grown until it is complete
        while True:
            more = cKDTree(c[near]).query(c,distance_upper_bound=tol)[0] < tol
            if more.sum() == near.sum():
                break
            near = more
        centre = c[near].mean(axis=0)
        c = c[~near]
        dist = np.sort(tree.query(centre,k=4)[0])
        v = np.array(sorted(tree.query_ball_point(centre,dist[0]+tol)))
        if len(v) < 4:
            v = tree.query(centre,k=4)[1]
        at, sh = atoms[v], shifts[v]+base[atoms[v]]
        order = np.lexsort((sh[:,2],sh[:,1],sh[:,0],at))
        at, sh = at[order], sh[order]
        key = (tuple(at),tuple((sh-sh[0]).ravel()))                            #the same hole, found on both sides of a face of the cell
        if key not in seen:
            seen.add(key)
            sites.append((at,sh-sh[0]))
            radii.append(dist.mean())
    order = sorted(range(len(sites)),key=lambda k: (len(sites[k][0]),tuple(sites[k][0])))
    return [sites[k] for k in order], np.array([radii[k] for k in order])

class Sites:#The sites : their vertices (atom, lattice shift), padded with -1 to the largest number of vertices
    def __init__(self,kind,vertices,p):
        self.kind = kind
        self.nv = np.array([len(a) for a,_ in vertices])
        width = self.nv.max()
        self.atoms = -np.ones((len(vertices),width),dtype=np.int64)
        self.shifts = np.zeros((len(vertices),width,3))
        for k,(a,t) in enumerate(vertices):
            self.atoms[k,:len(a)] = a
            self.shifts[k,:len(a)] = t
        self.weight = (self.atoms >= 0)/self.nv[:,None]                        #1/number of vertices ; 0 for the padding
        self.p = p
        self.centres = np.einsum('sv,svk->sk',self.weight,p[self.atoms]+self.shifts)
        self.n = len(vertices)

    def vertices_at(self,u,sites=slice(None)):#Vertices (snapshot, site, vertex, 3) in the frame of the crystal, u (snapshot, atom, 3) the displacements
        return (self.p[self.atoms[sites]]+self.shifts[sites])[None]+u[:,self.atoms[sites]]

    def sizes(self,u,cells,sites=slice(None)):#Size of each site : length of the bond, mean distance centre - vertices of a void ; (snapshot, site), A
        v = self.vertices_at(u,sites)
        w = self.weight[sites]
        c = np.einsum('sv,tsvk->tsk',w,v)
        d = np.linalg.norm(np.einsum('tsvk,tkl->tsvl',v-c[:,:,None],cells),axis=3)
        return (w[None]*d).sum(axis=2)*(2.0 if self.kind == 'bond' else 1.0)

def assign(sites,h,u,cells,tree,treesite,every=False):#Site of the atoms h (snapshot, atom, 3 ; reduced, in the frame of the crystal) : the best of the KNEAR nearest
    #mean positions, the one of nearest centre at this snapshot (every : among all the sites, for the tests) ; and the distances to the vertices of this site (A) and, for a bond, the cosine of the angle
    nt, nm = h.shape[:2]
    w = sites.weight
    flat = h.reshape(-1,3)
    it = np.repeat(np.arange(nt),nm)
    if every:
        cand = np.tile(np.arange(sites.n),(len(flat),1))
    else:
        k = min(KNEAR,tree.n)
        cand = treesite[tree.query((flat-np.floor(flat)) @ cells.mean(axis=0),k=k)[1].reshape(len(flat),k)]
    best = np.empty(len(flat),dtype=np.int64)
    vectors = np.empty((len(flat),sites.atoms.shape[1],3))
    step = max(1,CHUNK//(cand.shape[1]*sites.atoms.shape[1]*3))
    for a in range(0,len(flat),step):
        s, t = cand[a:a+step], it[a:a+step]
        v = sites.p[sites.atoms[s]]+sites.shifts[s]+u[t[:,None,None],sites.atoms[s]]
        c = np.einsum('qsv,qsvk->qsk',w[s],v)
        r = flat[a:a+step][:,None]-c
        r = r-np.round(r)
        b = np.linalg.norm(np.einsum('qsk,qkl->qsl',r,cells[t]),axis=2).argmin(axis=1)
        q = np.arange(len(b))
        best[a:a+step] = s[q,b]
        vectors[a:a+step] = np.einsum('qvk,qkl->qvl',v[q,b]-c[q,b][:,None]-r[q,b][:,None],cells[t])      #from the atom to the vertices
    dist = np.linalg.norm(vectors,axis=2)
    cos = (vectors[:,0]*vectors[:,1]).sum(axis=1)/(dist[:,0]*dist[:,1]) if sites.kind == 'bond' else np.zeros(len(flat))
    return best.reshape(nt,nm), dist.reshape(nt,nm,-1), cos.reshape(nt,nm)

def site_tree(sites,cell,d1):#Search tree of the mean centres and of their images around the cell, and the site of each of its points
    q = sites.centres-np.floor(sites.centres)
    pts, which, _ = with_images(q,cell,2.5*d1)
    return cKDTree(pts), which

def site_batch(task,umdfile,offsets,natom,sampling,first,mobile,frame,sites,cell,d1,kept):#The snapshots a to b of the selection : the site of every mobile atom, the
    #distances to its vertices and the angle ; the sizes of the kept sites ; for all the sites, the sums of their sizes with and without an atom ; the
    #sums of F^2/m and of m v^2 of the mobile atoms are taken in vibration_time
    a, b = task
    x, cells = umdpf.read_atoms_at(umdfile,offsets[first+a*sampling],natom,b-a,sampling,0,3,cells=True)
    u, d = displacements(x[:,frame],sites.p)
    h = x[:,mobile]-d[:,None]
    tree, which = site_tree(sites,cell,d1)
    best, dist, cos = assign(sites,h,u,cells,tree,which)
    occ, empty = np.zeros((2,sites.n)), np.zeros((2,sites.n))
    trapsizes = None
    if sites.kind != 'atom':
        step = max(1,CHUNK//(sites.n*sites.atoms.shape[1]*3))
        for s in range(0,b-a,step):
            size = sites.sizes(u[s:s+step],cells[s:s+step])
            held = np.zeros(size.shape,dtype=bool)
            held[np.arange(len(size))[:,None],best[s:s+step]] = True
            occ += np.array([held.sum(axis=0),(size*held).sum(axis=0)])
            empty += np.array([(~held).sum(axis=0),(size*~held).sum(axis=0)])
        if len(kept):
            trapsizes = sites.sizes(u,cells,kept).astype(np.float32)
    return best.astype(np.int32), dist.astype(np.float32), cos.astype(np.float32), occ, empty, trapsizes

def vibration_time(umdfile,offsets,natom,mobile,masses,dt,sample):#Mean period of the vibrations of the mobile atoms (fs), 2 pi/omega with the Einstein frequency omega^2 =
    #<a^2>/<v^2>, the accelerations from the forces, else from the changes of the velocities between consecutive snapshots ; None without velocities
    a2 = v2 = dv2 = w2 = 0.0
    for k in sample:
        x = umdpf.read_atoms_at(umdfile,offsets[k],natom,1,1,9,6)[0,mobile]
        a2 += ((x[:,3:]/(masses[:,None]*AMU_A2FS2))**2).sum()
        v2 += (x[:,:3]**2).sum()
        if k+1 < len(offsets):
            y = umdpf.read_atoms_at(umdfile,offsets[k+1],natom,1,1,9,3)[0,mobile]
            dv2 += ((y-x[:,:3])**2).sum()
            w2 += 0.5*((y**2).sum()+(x[:,:3]**2).sum())
    if a2 > 0.0 and v2 > 0.0:
        return 2*np.pi*np.sqrt(v2/a2), 'forces'
    if dv2 > 0.0 and w2 > 0.0 and dv2 < w2:
        return 2*np.pi*dt*np.sqrt(w2/dv2), 'velocities'
    return None, ''

def stays_of(b,shortest):#Stays of one atom from its nearest site at every snapshot, b : (sites, first snapshots). A site counts when the atom keeps it for at least
    #shortest snapshots in a row ; what lies between two stays belongs to the former one, what precedes the first stay to the first one
    start = np.r_[0,np.flatnonzero(np.diff(b))+1]
    length = np.diff(np.r_[start,len(b)])
    keep = length >= shortest
    if not keep.any():
        keep = length == length.max()
        keep[np.argmax(keep)+1:] = False
    start, site = start[keep], b[start[keep]]
    new = np.r_[True,np.diff(site) != 0]
    start = start[new]
    start[0] = 0
    return site[new], start

def follow(S,shortest):#The stays of all the atoms, and their site at every snapshot
    F = np.empty_like(S)
    stays = []
    for m in range(S.shape[1]):
        site, start = stays_of(S[:,m],shortest)
        F[:,m] = np.repeat(site,np.diff(np.r_[start,len(S)]))
        stays.append((site,start))
    return stays, F

def trap_periods(bound):#Periods of one atom in (True) and out of the trap : (in the trap, first snapshot, length)
    start = np.r_[0,np.flatnonzero(np.diff(bound.astype(np.int8)))+1]
    return bound[start], start, np.diff(np.r_[start,len(bound)])

def count_shells(sites,seeds,pairs):#Shell of every site : 0 for the seeds, then the neighbours, -1 when not reached. Neighbours : sites that share a vertex (the same
    #periodic image does not matter), or first neighbours (pairs) for the kind atom
    shell = -np.ones(sites.n,dtype=np.int64)
    shell[seeds] = 0
    s = 0
    while True:
        if sites.kind == 'atom':
            reached = shell == s
            new = np.zeros(sites.n,dtype=bool)
            new[pairs[1][reached[pairs[0]]]] = True
            new[pairs[0][reached[pairs[1]]]] = True
        else:
            touched = np.zeros(len(sites.p)+1,dtype=bool)
            touched[sites.atoms[shell == s]] = True
            touched[-1] = False                                                 #the padding
            new = touched[sites.atoms].any(axis=1)
        new &= shell < 0
        if not new.any():
            return shell
        s += 1
        shell[new] = s

def coupling(size,local,S,F,groups,shortest,half):#In the trap : size (snapshot, kept site), local : number of a site among the kept ones (-1) ; groups : the sites of each
    #trap atom. Fraction of the snapshots in which the site of the atom is the largest of its group, the same for independent choices, mutual information
    #of the two (bits) and its largest value, mean size of the occupied, of the other sites, of the sites of an empty trap ; the curves around the jumps
    n = same = expected = info = most = 0.0
    sums = np.zeros((3,2))
    curves, lags = [], []
    kernel = np.ones(2*(int(shortest)//2)+1)                                    #odd : no shift in time
    for g in groups:
        k = local[g]
        z = size[:,k]
        number = -np.ones(len(local)+1,dtype=np.int64)
        number[g] = np.arange(len(g))
        raw = number[S]                                                         #(snapshot, atom) : the site of the atom in the group, else -1
        inside = (raw >= 0) & (number[F] >= 0)
        one = inside.sum(axis=1) == 1
        none = (raw < 0).all(axis=1) & (number[F] < 0).all(axis=1)
        sums[2] += (none.sum()*len(g),z[none].sum())
        if one.any():
            at = raw[one,inside[one].argmax(axis=1)]
            T = np.zeros((len(g),len(g)))
            np.add.at(T,(at,z[one].argmax(axis=1)),1)
            m = T.sum()
            T /= m
            p, q = T.sum(axis=1), T.sum(axis=0)
            w = T > 0
            n += m
            same += m*np.trace(T)
            expected += m*(p*q).sum()
            info += m*(T[w]*np.log2(T[w]/np.outer(p,q)[w])).sum()
            most += -m*(p[p > 0]*np.log2(p[p > 0])).sum()
            held = z[one][np.arange(int(m)),at]
            sums[0] += (m,held.sum())
            sums[1] += (m*(len(g)-1),z[one].sum()-held.sum())
        for a in range(S.shape[1]):#jumps from one site of the group to another, the atom in the group from half before to half after
            f = number[F[:,a]]
            for t in np.flatnonzero((np.diff(f) != 0) & (f[1:] >= 0) & (f[:-1] >= 0))+1:
                if t-half < 0 or t+half+1 > len(f) or (f[t-half:t+half+1] < 0).any():
                    continue
                old, new = z[t-half:t+half+1,f[t-1]], z[t-half:t+half+1,f[t]]
                curves.append((old,new))
                norm = np.convolve(np.ones(2*half+1),kernel,'same')
                gap = np.convolve(new-old,kernel,'same')/norm
                cross = np.flatnonzero((gap[:-1] <= 0) & (gap[1:] > 0))-half+1
                if len(cross):
                    lags.append(cross[np.argmin(np.abs(cross))])
    means = np.full(3,np.nan)
    means[sums[:,0] > 0] = sums[sums[:,0] > 0,1]/sums[sums[:,0] > 0,0]
    scale = max(n,1.0)
    return n, same/scale, expected/scale, info/scale, most/scale, means, np.array(curves,dtype=float), np.array(lags,dtype=float)

def plot_sites(folder,title,pdf,interactive):#Four panels from the files of the folder : the shell of the first atom against time, the free energy of the shells (or the
    #occupation of the sites without a trap), the jumps against the shortest stay, the size of the sites around the jumps (or the lengths of the jumps)
    import matplotlib.pyplot as plt
    from vibrations_umd import read_table
    q = {}
    for line in open(os.path.join(folder,'summary.dat')):
        w = line.rstrip('\n').split('\t')
        if not line.startswith('#') and len(w) == 3 and w[0] != 'quantity':
            q[w[0]] = (float(w[1]),float(w[2]))
    fig, axes = plt.subplots(2,2,figsize=(11.5,7.8),facecolor=SURFACE)
    fig.subplots_adjust(left=0.075,right=0.98,top=0.9,bottom=0.13,hspace=0.36,wspace=0.22)
    fig.suptitle(title,x=0.075,ha='left',color=TEXT,fontsize=12)
    for ax in axes.flat:
        ax.set_facecolor(SURFACE)
        ax.grid(color=GRID,lw=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(colors=MUTED,labelsize=9)
        for side in ('top','right'):
            ax.spines[side].set_visible(False)
        for side in ('left','bottom'):
            ax.spines[side].set_color(GRID)
    def name(ax,head,x,y):
        ax.set_title(head,loc='left',fontsize=10,color=TEXT)
        ax.set_xlabel(x,color=MUTED,fontsize=9)
        ax.set_ylabel(y,color=MUTED,fontsize=9)
    trap = os.path.isfile(os.path.join(folder,'periods.dat'))
    head, track = read_table(os.path.join(folder,'stays.dat'))
    first = track[track[:,0] == track[0,0]]
    t0 = first[:,head.index('start_(fs)')]/1000
    y = first[:,head.index('shell' if trap else 'site')]
    end = t0[-1]+first[-1,head.index('length_(fs)')]/1000
    ax = axes[0,0]
    if trap:
        ax.yaxis.get_major_locator().set_params(integer=True)
    ax.step(np.r_[t0,end],np.r_[y,y[-1]],where='post',color=COLORS[0],lw=1.4)
    name(ax,('Shell' if trap else 'Site')+' of atom '+str(int(track[0,0]))+(' (0 : in the trap)' if trap else ''),'time (ps)','shell' if trap else 'site')
    head, table = read_table(os.path.join(folder,'shells.dat'))
    ax = axes[0,1]
    if trap:
        f, e = table[:,head.index('F_(eV)')], table[:,head.index('F_error_(eV)')]
        ax.axhline(0,color=MUTED,lw=0.8)
        ax.errorbar(table[:,0],f,yerr=e,fmt='o',ms=7,color=COLORS[0],ecolor=COLORS[0],elinewidth=1.2,capsize=3)
        ax.xaxis.get_major_locator().set_params(integer=True)
        name(ax,'Free energy of a site, relative to the sites out of the trap','shell around the trap','F (eV)')
    else:
        ax.bar([str(int(v)) for v in table[:,1]],table[:,head.index('occupation')],color=COLORS[0],width=0.5)
        name(ax,'Time spent in the sites','vertices of the site','fraction of the time')
    head, table = read_table(os.path.join(folder,'persistence.dat'))
    ax = axes[1,0]
    ax.plot(table[:,0],table[:,1],'-o',color=COLORS[0],lw=2,ms=7)
    ax.axvline(q['shortest_stay_(fs)'][0],color=MUTED,lw=1,ls='--')
    ax.annotate('used',(q['shortest_stay_(fs)'][0],1),xycoords=('data','axes fraction'),xytext=(4,-10),textcoords='offset points',color=MUTED,fontsize=9)
    if (table[:,1] > 0).all():
        ax.set_yscale('log')
    name(ax,'Jumps against the shortest stay that counts','shortest stay (fs)','jumps')
    ax = axes[1,1]
    around = os.path.join(folder,'around_jumps.dat')
    if os.path.isfile(around):
        head, table = read_table(around)
        for k,(label,c) in enumerate((('site left',COLORS[1]),('site taken',COLORS[0]))):
            ax.plot(table[:,0],table[:,1+2*k],color=c,lw=2,label=label)
            ax.fill_between(table[:,0],table[:,1+2*k]-table[:,2+2*k],table[:,1+2*k]+table[:,2+2*k],color=c,alpha=0.18,lw=0)
        ax.axvline(0,color=MUTED,lw=0.8)
        ax.legend(frameon=False,fontsize=9,labelcolor=TEXT)
        name(ax,'Size of the two sites around a jump in the trap (mean of %d)' % q['jumps_averaged'][0],'time from the jump (fs)','size (A)')
    else:
        if q['jumps'][0] > 0:
            head, table = read_table(os.path.join(folder,'jumps.dat'))
            ax.hist(table[:,head.index('length_(A)')],bins=40,color=COLORS[0],edgecolor=SURFACE)
        name(ax,'Lengths of the jumps','length (A)','jumps')
    if pdf:
        fig.savefig(os.path.join(folder,'sites.pdf'),facecolor=SURFACE)
        print('Figure written in',os.path.join(folder,'sites.pdf'))
    if interactive:
        umdpf.page_buttons(fig,1,None,None,[0.88,0.015,0.1,0.045])
        plt.show()
    plt.close(fig)


OUTPUTS = ('summary.dat','shells.dat','sites.dat','stays.dat','jumps.dat','persistence.dat','periods.dat','around_jumps.dat','sites.pdf')

def main(argv):
    umdpf.headerumd()
    start = time.time()
    umdfile = ''
    mobile = trap = lattice = None
    kind = 'bond'
    blen = shortest = None
    reach = 0
    window = 200.0
    InitialStep, Nsteps = 0, 1
    nCores = None
    view = pdf = False
    usage = 'sites_umd.py -f <umdfile> -m <mobile elements> -t <trap elements> -k <bond|atom|void> -l <elements that make the sites> -b <bond length> -d <shortest stay> -r <shells of the trap> -w <window> -i <InitialStep> -s <Sampling> -c <cores> -v -p'
    try:
        opts, arg = getopt.getopt(argv,"hf:m:t:k:l:b:d:r:w:i:s:c:vp")
    except getopt.GetoptError:
        print(usage)
        sys.exit(2)
    for opt, arg in opts:
        if opt == '-h':
            print('Program to analyze the interstitial atoms of a solid : the sites they visit, their stays and jumps, and their trapping by an impurity. Usage :')
            print(usage)
            print('-f : UMD file. -f all : every *.umd.dat file of the current folder, one after the other.')
            print('-m : elements of the mobile atoms, separated by commas (e.g. H). All the other atoms are the lattice : it vibrates, it does not diffuse.')
            print('-t : elements of the trap, separated by commas (e.g. N). Default : no trap, the sites and the jumps only.')
            print('-k : kind of sites. bond (default) : the middle of two first neighbours (H in diamond, silicon, ice). atom : one lattice atom (H bonded to an')
            print('     O of an oxide). void : the holes between the atoms, tetrahedral (4 vertices), octahedral (6), ... (H, C, He in metals).')
            print('-l : elements that make the sites, separated by commas. Default : all the lattice. E.g. -k atom -l O for a proton in an oxide.')
            print('-b : largest distance of two first neighbours of the mean lattice, A. Default : the widest gap after the shortest distance ; check the')
            print('     number of neighbours that the script prints.')
            print('-d : shortest stay, fs : a site counts when the atom keeps it for this time without interruption ; shorter visits (vibrations across the')
            print('     border of two sites) belong to the former site. Default : two periods of the vibration of the mobile atoms, from their forces.')
            print('     persistence.dat gives the jumps against this time : it should be on a plateau.')
            print('-r : the trap is made of the shells 0 to r. Default 0 : the sites that have a trap atom as vertex, or nearest to it when the trap is not among')
            print('     the elements of -l. Shell n+1 : the neighbours of shell n (sites that share a vertex ; for -k atom the first neighbours).')
            print('-w : half-width of the window around the jumps, fs, for the size of the sites before and after. Default',window)
            print('-i : InitialStep. number of initial snapshots discarded. Default is 0.')
            print('-s : Sampling. one snapshot out of s is used. Default is 1. The time between two snapshots used must stay below the shortest stay.')
            print('-c : number of cores. Default is all.')
            print('-v : plot ; -p : the same plot in sites.pdf')
            print('Any cell, cells changing at every snapshot (NPT) ; a drift of the whole crystal is taken out.')
            print('Outputs, in the folder <base>.sites.<kind>.<mobile>-<trap> :')
            print('  summary.dat : the lattice, the sites, the stays, the jumps (rate, length, diffusion coefficient of a random walk with these jumps, cosine')
            print('     of two successive jumps : -1 back and forth, 0 random) ; the trap : fraction of the time, escapes, captures, residence time,')
            print('     time out of the trap, free energy of a site of the trap ; geometry : distances to the vertices and angle ; size of the sites with')
            print('     and without an atom ; in the trap, whether the site of the atom is the largest (fraction, mutual information) and the time')
            print('     between this change and the jump')
            print('  shells.dat : per shell (without trap : per number of vertices), sites, fraction of the time, occupation per site, F = -kT ln(p/p_free)')
            print('  sites.dat : every site : its vertices (numbers of the atoms, from 0), centre (reduced), shell, occupation, number of stays')
            print('  stays.dat, jumps.dat : every stay and every jump ; periods.dat : the periods in and out of the trap')
            print('  persistence.dat : jumps, escapes and fraction of the time in the trap against the shortest stay')
            print('  around_jumps.dat : mean size of the site left and of the site taken, around the jumps inside the trap')
            print('The errors of the times and free energies come from the number of events, not of snapshots : a few escapes give them within about 50 %.')
            print('The diffusion coefficient itself comes from msd_umd.py.')
            sys.exit()
        elif opt == '-f':
            umdfile = str(arg)
        elif opt == '-m':
            mobile = arg.split(',')
        elif opt == '-t':
            trap = arg.split(',')
        elif opt == '-k':
            kind = str(arg)
        elif opt == '-l':
            lattice = arg.split(',')
        elif opt == '-b':
            blen = float(arg)
        elif opt == '-d':
            shortest = float(arg)
        elif opt == '-r':
            reach = int(arg)
        elif opt == '-w':
            window = float(arg)
        elif opt == '-i':
            InitialStep = int(arg)
        elif opt == '-s':
            Nsteps = int(arg)
        elif opt == '-c':
            nCores = int(arg)
        elif opt == '-v':
            view = True
        elif opt == '-p':
            pdf = True
    umdfile = umdpf.umd_input(umdfile)
    if not umdfile or not os.path.isfile(umdpf.real_path(umdfile)):
        umdpf.missing_umd(umdfile)
        sys.exit(1)
    if kind not in KINDS:
        print('-k :',', '.join(KINDS))
        sys.exit(2)
    if not mobile:
        print('give the elements of the mobile atoms with -m, e.g. -m H')
        sys.exit(2)
    if InitialStep < 0 or Nsteps < 1 or reach < 0 or window <= 0 or (blen is not None and blen <= 0) or (shortest is not None and shortest < 0):
        print('-i, -r, -d at least 0 ; -s at least 1 ; -b, -w above 0')
        sys.exit(2)
    MyCrystal, TimeStep = umdpf.Crystallization(umdfile)
    natom = MyCrystal.natom
    elements = np.array([MyCrystal.elements[k] for k in MyCrystal.typat])
    for group, option in ((mobile,'-m'),(trap or [],'-t'),(lattice or [],'-l')):
        for el in group:
            if el not in elements:
                print('no atom',el,'('+option+') in',umdfile,': its elements are',', '.join(MyCrystal.elements))
                sys.exit(1)
    if set(mobile) & set(trap or []) or set(mobile) & set(lattice or []):
        print('the mobile elements (-m) cannot be in the lattice (-l) nor in the trap (-t)')
        sys.exit(2)
    imob = np.flatnonzero(np.isin(elements,mobile))
    frame = np.flatnonzero(~np.isin(elements,mobile))                           #the atoms of the lattice ; below, atoms are counted in frame
    fel = elements[frame]
    inside = np.ones(len(frame),dtype=bool) if lattice is None else np.isin(fel,lattice)
    if inside.sum() < 2:
        print('fewer than 2 atoms make the sites : check -m and -l')
        sys.exit(1)
    base = umdfile[:-8] if umdfile.endswith('.umd.dat') else os.path.splitext(umdfile)[0]
    folder = base+'.sites.'+kind+'.'+''.join(mobile)+('-'+''.join(trap) if trap else '')
    umdpf.remove_former_outputs([os.path.join(folder,f) for f in OUTPUTS],[folder])

    offsets, allcells = umdpf.index_snapshots(umdfile,natom)
    chosen = np.arange(InitialStep,len(offsets),Nsteps)
    nsnap = len(chosen)
    dt = TimeStep*Nsteps
    if nsnap < 10 or dt <= 0:
        print('Only',nsnap,'snapshots, every',dt,'fs : nothing to follow')
        sys.exit(1)
    if np.isnan(allcells[chosen]).any():
        print('ERROR : snapshots of',umdfile,'without rprimd or acell lines')
        sys.exit(1)

    #1. the mean lattice
    sample = chosen[np.unique(np.linspace(0,nsnap-1,min(nsnap,NLATTICE)).astype(int))]
    ref = umdpf.read_atoms_at(umdfile,offsets[sample[0]],natom,1,1,0,3)[0,frame]
    nworkers = nCores or os.cpu_count() or 1
    size = max(1,len(sample)//30)
    tasks = [sample[a:a+size] for a in range(0,len(sample),size)]
    parts = list(umdpf.ordered_map(partial(lattice_batch,umdfile=umdfile,offsets=offsets,natom=natom,frame=frame,ref=ref),tasks,nworkers if len(sample)*natom > 20000 else 1))
    count = sum(p[0] for p in parts)
    mean = sum(p[1] for p in parts)/count
    cell = sum(p[3] for p in parts)/count
    third = max(1,len(parts)//3)
    early, late = (sum(p[1] for p in q)/sum(p[0] for p in q) for q in (parts[:third],parts[-third:]))
    p0 = ref+mean
    rms = np.sqrt(np.maximum(sum(p[2] for p in parts)/count-((mean @ cell)**2).sum(axis=1),0.0))
    found = first_shell(p0[inside],cell,blen)
    if found is None:
        print('no neighbours in the lattice within -b',blen)
        sys.exit(1)
    i, j, t, d, limit = found
    d1 = d.min()
    moved = np.linalg.norm((late-early) @ cell,axis=1) > MOVED*d1
    ninside = int(inside.sum())
    coordination = 2.0*len(d)/ninside
    print('Lattice :',len(frame),'atoms, mean of',count,'snapshots ; rms vibration',', '.join('%s %.3f A' % (el,np.sqrt((rms[fel == el]**2).mean())) for el in MyCrystal.elements if el in fel))
    print('First neighbours'+(' of '+','.join(lattice) if lattice else '')+' : %.3f to %.3f A (limit %.3f A%s), %.2f per atom' % (d1,d.max(),limit,', -b' if blen else '',coordination))
    if moved.any():
        print('WARNING :',int(moved.sum()),'atoms of the lattice moved to another place during the run (more than %.1f of the neighbour distance) : atoms' % MOVED,', '.join(str(frame[k]) for k in np.flatnonzero(moved)[:10]))
        if moved.mean() > MELTED:
            print('The lattice diffuses : this is not a solid, or these atoms are mobile too (-m)')
            sys.exit(1)

    #2. the sites
    place = np.flatnonzero(inside)                                             #the atoms that make the sites, in the lattice
    if kind == 'bond':
        vertices = [(np.array([place[a],place[b]]),np.array([[0,0,0],s])) for a,b,s in zip(i,j,t)]
    elif kind == 'atom':
        vertices = [(np.array([a]),np.zeros((1,3))) for a in place]
    else:
        holes, radii = voids(p0[inside],cell,d1)
        if not holes:
            print('no void found in the lattice')
            sys.exit(1)
        vertices = [(place[a],s) for a,s in holes]
    sites = Sites(kind,vertices,p0)
    nv, number = np.unique(sites.nv,return_counts=True)
    print('Sites :',sites.n,{'bond':'bonds','atom':'atoms','void':'voids : '+', '.join('%d with %d vertices' % (m,k) for k,m in zip(nv,number))}[kind],'; mobile atoms :',len(imob),'('+','.join(mobile)+')')
    shell = None
    groups = []
    if trap:
        traps = np.flatnonzero(np.isin(fel,trap))
        if inside[traps].all():
            groups = [np.flatnonzero((sites.atoms == a).any(axis=1)) for a in traps]
        else:
            for a in traps:
                r = sites.centres-p0[a]
                r = np.linalg.norm((r-np.round(r)) @ cell,axis=1)
                groups.append(np.flatnonzero(r < 1.25*r.min()))
        groups = [g for g in groups if len(g)]
        shell = count_shells(sites,np.unique(np.concatenate(groups)),(i,j))
        if reach >= shell.max():
            print('the trap, shells 0 to',reach,', holds every site : shells up to',shell.max())
            sys.exit(1)
        print('Trap :',len(traps),','.join(trap),'; sites per shell :',' '.join(str(x) for x in np.bincount(shell[shell >= 0])))
    if kind == 'atom' or not trap:
        kept = np.zeros(0,dtype=np.int64)
    else:
        kept = np.unique(np.concatenate(groups))
        if len(kept) > NSIZES:
            print('More than',NSIZES,'sites in the trap : the coupling of the atom and of the sites of the trap is computed for the first trap atoms only')
            few = np.cumsum([len(g) for g in groups]) <= NSIZES
            groups = [g for g,ok in zip(groups,few) if ok]
            kept = np.unique(np.concatenate(groups)) if groups else np.zeros(0,dtype=np.int64)

    #3. the site of every mobile atom at every snapshot
    masses = np.asarray(MyCrystal.masses,dtype=float)[np.asarray(MyCrystal.typat)[imob]]
    if shortest is None:
        period, source = vibration_time(umdfile,offsets,natom,imob,masses,TimeStep,sample[np.linspace(0,len(sample)-1,min(len(sample),500)).astype(int)])
        if period is None:
            print('No forces nor velocities in the file : the shortest stay cannot be found from the vibrations, give it with -d (fs)')
            sys.exit(1)
        shortest = PERIODS*period
        print('Vibration of the mobile atoms : mean period %.1f fs (from the %s) ; shortest stay %.1f fs' % (period,source,shortest))
    nshort = max(1,int(np.ceil(shortest/dt-1.0e-9)))
    if nshort < 2:
        print('WARNING : the snapshots used, every',dt,'fs, do not resolve the shortest stay of %.1f fs : every change of site counts, and fast jumps are lost' % shortest)
    tasks = umdpf.batch_ranges(nsnap,(offsets[1]-offsets[0])*Nsteps,nCores)
    S, D, C, Z = [], [], [], []
    occ, empty = np.zeros((2,sites.n)), np.zeros((2,sites.n))
    for part in umdpf.ordered_map(partial(site_batch,umdfile=umdfile,offsets=offsets,natom=natom,sampling=Nsteps,first=InitialStep,mobile=imob,frame=frame,sites=sites,cell=cell,d1=d1,kept=kept),tasks,nCores):
        S.append(part[0])
        D.append(part[1])
        C.append(part[2])
        occ += part[3]
        empty += part[4]
        if part[5] is not None:
            Z.append(part[5])
    S, D, C = np.concatenate(S), np.concatenate(D), np.concatenate(C)
    nmob = len(imob)
    total = nsnap*nmob
    stays, F = follow(S,nshort)
    print(nsnap,'snapshots of',dt,'fs read ; the atoms are in the site of their stay %.1f %% of the time' % (100.0*(S == F).mean()))

    #the jumps
    centre = sites.centres
    jumps, cosines = [], []
    for m,(site,first) in enumerate(stays):
        v = centre[site[1:]]-centre[site[:-1]]
        v = (v-np.round(v)) @ cell
        r = np.linalg.norm(v,axis=1)
        jumps += [(imob[m],first[k+1],site[k],site[k+1],r[k]) for k in range(len(r))]
        if len(r) > 1:
            cosines.append((v[1:]*v[:-1]).sum(axis=1)/(r[1:]*r[:-1]))
    jumps.sort(key=lambda x: (x[1],x[0]))
    njump = len(jumps)
    length = np.array([x[4] for x in jumps])
    ps = total*dt/1000.0                                                        #time of all the atoms, ps
    q = []                                                                      #the summary : quantity, value, error
    def add(key,value,error=np.nan):
        q.append((key,value,error))
    nan = float('nan')
    poisson = lambda n: 1.0/np.sqrt(n) if n > 0 else nan
    add('lattice_atoms',len(frame))
    add('lattice_atoms_moved',int(moved.sum()))
    add('first_neighbours_per_atom',coordination)
    add('neighbour_limit_(A)',limit)
    add('mobile_atoms',nmob)
    add('sites',sites.n)
    add('snapshots',nsnap)
    add('time_(ps)',(nsnap*dt)/1000.0)
    add('shortest_stay_(fs)',shortest)
    add('time_in_the_site_of_the_stay',(S == F).mean())
    add('jumps',njump)
    add('jump_rate_per_atom_(/ps)',njump/ps,njump/ps*poisson(njump))
    add('mean_stay_(ps)',ps/njump if njump else nan,ps/njump*poisson(njump) if njump else nan)
    add('jump_length_(A)',length.mean() if njump else nan)
    add('D_random_walk_(m2/s)',(length**2).sum()/(6*ps)*1.0e-8 if njump else nan,(length**2).sum()/(6*ps)*1.0e-8*poisson(njump) if njump else nan)
    add('cosine_of_successive_jumps',np.concatenate(cosines).mean() if cosines else nan)
    if nmob > 1:
        crowd = np.sort(F,axis=1)
        add('time_sharing_a_site',((np.diff(crowd,axis=1) == 0).sum(axis=1) > 0).mean())
    T = read_temperatures(umdfile)[chosen[:]].mean()
    add('temperature_(K)',T)
    kT = KB*T
    visits = np.zeros(sites.n,dtype=np.int64)
    for site,_ in stays:
        np.add.at(visits,site,1)
    occupation = np.bincount(F.ravel(),minlength=sites.n)/total

    #the shells, or the kinds of voids
    comments = [os.path.basename(umdfile)+' : sites of '+','.join(mobile)+', '+kind+('' if not trap else ', trap '+','.join(trap))+' ; '+str(nsnap)+' snapshots of '+str(dt)+' fs, shortest stay %.4g fs' % shortest]
    if trap:
        numbers = np.unique(shell)
        numbers = np.r_[numbers[numbers >= 0],numbers[numbers < 0]]
        member = [shell == s for s in numbers]
        free = (shell > reach) | (shell < 0)
        pfree = occupation[free].sum()/free.sum()
        isbound = ~free[F]
    else:
        numbers = np.arange(len(nv))
        member = [sites.nv == k for k in nv]
    rows = []
    for s,m in zip(numbers,member):
        inshell = m[F]
        p = occupation[m].sum()
        entries = int((np.diff(inshell.astype(np.int8),axis=0) == 1).sum()+inshell[0].sum())
        error = nan
        if p > 0:
            error = p*np.sqrt((1.0-p))*np.sqrt(2.0/entries)                    #stays and absences of exponential lengths : d ln(p/(1-p)) = sqrt(2/n)
            error = max(error,mean_error(inshell.mean(axis=1))) if 0 < p < 1 else 0.0
        rows.append([s,int(m.sum()),p,error,p/m.sum(),entries])
    if trap:
        for row in rows:
            p = row[4]
            row += [-kT*np.log(p/pfree) if p > 0 and pfree > 0 else nan,kT*np.sqrt(2.0/row[5]) if row[5] else nan]
        labels = ['shell','sites','occupation','error','occupation_per_site','entries','F_(eV)','F_error_(eV)']
    else:
        for row,k in zip(rows,nv):
            row.insert(1,int(k))
        labels = ['class','vertices','sites','occupation','error','occupation_per_site','entries']

    #4. the trap
    periods = []
    if trap:
        escapes = captures = 0
        for m in range(nmob):
            isin, first, n = trap_periods(isbound[:,m])
            periods += [(imob[m],first[k],n[k],int(isin[k]),int(k == 0 or k == len(n)-1)) for k in range(len(n))]
            escapes += int(isin[:-1].sum())
            captures += int((~isin[:-1]).sum())
        tin, tout = isbound.sum()*dt/1000.0, (~isbound).sum()*dt/1000.0
        nin, nout = int((~free).sum()), int(free.sum())
        add('trap_fraction_of_the_time',isbound.mean())
        add('trap_escapes',escapes)
        add('trap_captures',captures)
        add('trap_residence_time_(ps)',tin/escapes if escapes else nan,tin/escapes*poisson(escapes) if escapes else nan)
        add('time_out_of_the_trap_(ps)',tout/captures if captures else nan,tout/captures*poisson(captures) if captures else nan)
        add('trap_free_energy_per_site_(eV)',-kT*np.log((tin/nin)/(tout/nout)) if tin > 0 and tout > 0 else nan,
            kT*np.sqrt(1.0/escapes+1.0/captures) if escapes and captures else nan)
        both = np.array([(~free[x[2]]) and (~free[x[3]]) for x in jumps],dtype=bool)
        none = np.array([free[x[2]] and free[x[3]] for x in jumps],dtype=bool)
        add('jumps_inside_the_trap',int(both.sum()))
        add('jump_rate_inside_the_trap_(/ps)',both.sum()/tin if tin > 0 else nan,both.sum()/tin*poisson(both.sum()) if tin > 0 else nan)
        add('jumps_out_of_the_trap',int(none.sum()))
        add('jump_rate_out_of_the_trap_(/ps)',none.sum()/tout if tout > 0 else nan,none.sum()/tout*poisson(none.sum()) if tout > 0 else nan)

    #geometry : the distances to the vertices and the angle in the nearest site, when it is that of the stay
    good = S == F
    def geometry(which,label,trapped):
        if not which.any():
            return
        dist, at = D[which], sites.atoms[S[which]]
        real = at >= 0
        if trapped:
            istrap = np.isin(at,traps) & real
            other = real & ~istrap
            if istrap.any():
                add('distance_to_the_trap_atom_(A)',dist[istrap].mean(),nan)
            if other.any():
                add('distance_to_the_other_vertices_in_the_trap_(A)',dist[other].mean(),nan)
        elif kind == 'bond':
            two = np.sort(dist,axis=1)
            add('distance_to_the_nearest_vertex'+label+'_(A)',two[:,0].mean())
            add('distance_to_the_other_vertex'+label+'_(A)',two[:,1].mean())
        else:
            add('distance_to_the_vertices'+label+'_(A)',dist[real].mean())
        if kind == 'bond':
            angle = np.degrees(np.arccos(np.clip(C[which],-1,1)))
            add('angle_at_the_atom'+('_in_the_trap' if trapped else label)+'_(deg)',angle.mean())
    if trap:
        near = np.zeros(sites.n,dtype=bool)
        near[shell == 0] = True
        geometry(good & near[S],'',True)
        geometry(good & free[S],'_out_of_the_trap',False)
    else:
        geometry(good,'',False)

    #5. the coupling with the lattice
    around = None
    if kind != 'atom':
        def mean_size(z,m):
            return z[1][m].sum()/z[0][m].sum() if z[0][m].sum() > 0 else nan
        for label,m in ((('_in_the_trap',~free),('_out_of_the_trap',free)) if trap else (('',np.ones(sites.n,dtype=bool)),)):
            add('size_of_a_site_with_an_atom'+label+'_(A)',mean_size(occ,m))
            add('size_of_a_site_without_atom'+label+'_(A)',mean_size(empty,m))
    if len(kept):
        local = -np.ones(sites.n,dtype=np.int64)
        local[kept] = np.arange(len(kept))
        half = max(1,int(round(window/dt)))
        n, same, expected, info, most, means, curves, lags = coupling(np.concatenate(Z),local,S,F,groups,nshort,half)
        if n:
            add('trap_site_with_the_atom_(A)',means[0])
            add('other_sites_of_the_same_trap_(A)',means[1])
            add('sites_of_an_empty_trap_(A)',means[2])
            add('atom_in_the_largest_site',same)
            add('atom_in_the_largest_site_if_independent',expected)
            add('mutual_information_(bits)',info)
            add('mutual_information_largest_(bits)',most)
        add('jumps_averaged',len(curves))
        if len(lags):
            add('largest_site_changes_after_the_jump_(fs)',np.median(lags)*dt)
            add('half_of_the_changes_within_(fs)',np.median(np.abs(lags))*dt)
        if len(curves):
            av = curves.mean(axis=0)
            er = curves.std(axis=0,ddof=1)/np.sqrt(len(curves)) if len(curves) > 1 else np.zeros_like(av)
            around = [np.arange(-half,half+1)*dt,av[0],er[0],av[1],er[1]]

    #the files
    os.makedirs(folder,exist_ok=True)
    out = lambda name: os.path.join(folder,name)
    fmt = lambda x: '%d' % x if isinstance(x,(int,np.integer)) else '%.6g' % x
    with open(out('summary.dat'),'w') as f:
        f.write('# sites_umd.py, '+comments[0]+'\n')
        f.write('# errors : from the number of events (relative error 1/sqrt(n)) ; nan : not estimated\n')
        f.write('quantity\tvalue\terror\n')
        for key,value,error in q:
            f.write(key+'\t'+fmt(value)+'\t'+fmt(error)+'\n')
    def columns(rows,n):
        return [[fmt(r[k]) for r in rows] for k in range(n)]
    write_columns(out('shells.dat'),comments+(['F = -kT ln(occupation per site / mean of the sites out of the trap (shells above '+str(reach)+')), T = %.1f K ; shell -1 : not linked to the trap' % T] if trap else []),labels,columns(rows,len(labels)))
    reduced = centre-np.floor(centre)
    write_columns(out('sites.dat'),comments+['vertices : numbers of the atoms in the UMD file, from 0'],['site','vertices','a','b','c','shell','occupation','stays'],
                  [range(sites.n),['-'.join(str(frame[a]) for a in row if a >= 0) for row in sites.atoms]]+[['%.5f' % x for x in reduced[:,k]] for k in range(3)]+
                  [shell if trap else ['-']*sites.n,['%.6g' % x for x in occupation],visits])
    time0 = (chosen[0]+1)*TimeStep
    rows2 = []
    for m,(site,first) in enumerate(stays):
        n = np.diff(np.r_[first,nsnap])
        rows2 += [(imob[m],time0+first[k]*dt,n[k]*dt,site[k],shell[site[k]] if trap else -1,int(k == 0 or k == len(n)-1)) for k in range(len(n))]
    write_columns(out('stays.dat'),comments+['start : time of the first snapshot of the stay, the first snapshot of the file at one timestep ; cut 1 : the stay begins or ends with the run'],['atom','start_(fs)','length_(fs)','site','shell','cut'],columns(rows2,6))
    write_columns(out('jumps.dat'),comments,['atom','time_(fs)','from_site','to_site','from_shell','to_shell','length_(A)'],
                  columns([(x[0],time0+x[1]*dt,x[2],x[3],shell[x[2]] if trap else -1,shell[x[3]] if trap else -1,x[4]) for x in jumps],7))
    if trap:
        write_columns(out('periods.dat'),comments+['trapped 1 : in the trap (shells 0 to '+str(reach)+') ; cut 1 : the period begins or ends with the run'],['atom','start_(fs)','length_(fs)','trapped','cut'],
                      columns([(x[0],time0+x[1]*dt,x[2]*dt,x[3],x[4]) for x in periods],5))
    table = []
    for w in DWELLS:
        n = max(1,int(np.ceil(w*shortest/dt-1.0e-9)))
        if table and table[-1][0] == n*dt:
            continue
        st, G = (stays,F) if n == nshort else follow(S,n)
        row = [n*dt,sum(len(site)-1 for site,_ in st)]
        if trap:
            g = ~free[G]
            row += [int(((~g[1:]) & g[:-1]).sum()),g.mean()]
        table.append(row)
    write_columns(out('persistence.dat'),comments,['shortest_stay_(fs)','jumps']+(['escapes','trap_fraction'] if trap else []),columns(table,len(table[0])))
    if around is not None:
        write_columns(out('around_jumps.dat'),comments+['mean over '+str(len(curves))+' jumps between two sites of the trap ; sizes in A : '+('length of the bond' if kind == 'bond' else 'mean distance centre - vertices')],
                      ['time_(fs)','site_left','error','site_taken','error'],[['%.6g' % x for x in c] for c in around])

    print('\nJumps :',njump,'; per atom %.4g /ps ; mean stay %.4g ps ; mean length %.3f A' % (njump/ps,ps/njump if njump else nan,length.mean() if njump else nan))
    print('   against the shortest stay (fs : jumps) :',', '.join('%g : %d' % (r[0],r[1]) for r in table))
    twice = [r[1] for r in table if r[0] >= 2*nshort*dt-dt]
    if njump and twice and twice[0] < PLATEAU*njump:
        print('   WARNING : %d of these jumps are followed by a stay shorter than %g fs : slow vibrations across the border of two sites (librations), or sites' % (njump-twice[0],2*shortest))
        print('             really left that fast. Look for the plateau of the jumps in persistence.dat, and give the shortest stay with -d')
    value = dict((k,(v,e)) for k,v,e in q)
    if trap:
        print('Trap : %.2f %% of the time ; %d escapes, %d captures' % (100*isbound.mean(),escapes,captures))
        if escapes:
            print('   residence time %.4g +/- %.2g ps' % value['trap_residence_time_(ps)'],end='')
            print(' ; out of the trap %.4g +/- %.2g ps' % value['time_out_of_the_trap_(ps)'] if captures else '')
        if escapes and captures:
            print('   free energy of a site of the trap %.3f +/- %.2g eV at %.0f K' % (*value['trap_free_energy_per_site_(eV)'],T))
        print('   F (eV) per shell :',', '.join('%d : %.2f +/- %.2f' % (r[0],r[6],r[7]) if r[2] > 0 else '%d : never visited' % r[0] for r in rows))
        if escapes == 0:
            print('   WARNING : no escape : the run does not give the residence time, and the free energies only tell where the atoms were at its beginning')
        elif escapes < 10:
            print('   WARNING : only',escapes,'escapes : the times and the free energy of the trap are known within about %d %% and kT x %.1f' % (round(100*poisson(escapes)),np.sqrt(2.0/escapes)))
    if 'mutual_information_(bits)' in value:
        print('Coupling : site of the atom %.3f A, the others of the same trap %.3f A' % (means[0],means[1])+(', an empty trap %.3f A' % means[2] if means[2] == means[2] else ''))
        print('   the atom is in the largest site in %.2f %% of the snapshots (%.1f %% if independent) ; mutual information %.3f of %.3f bits' % (100*same,100*expected,info,most))
        if len(lags):
            print('   the largest site changes %+g fs after the jump (median of %d), half of them within %g fs' % (np.median(lags)*dt,len(lags),np.median(np.abs(lags))*dt))
    print('\nFolder',folder,'written')
    if view or pdf:
        if not view:
            import matplotlib
            matplotlib.use('Agg')
        plot_sites(folder,os.path.basename(base)+' : '+','.join(mobile)+' in the '+{'bond':'bonds','atom':'sites of the atoms','void':'voids'}[kind]+(', trap '+','.join(trap) if trap else ''),pdf,view)
    print('runtime : ',round(time.time()-start,1),' s')


if __name__ == "__main__":
    if not umdpf.run_on_all(sys.argv[1:],main):
        main(sys.argv[1:])
