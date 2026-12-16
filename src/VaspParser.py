#!/usr/bin/env python3
###
##AUTHORS: RAZVAN CARACAS, ANAIS KOBSCH, NATALIA SOLOMATOVA, XI ZHU
###

import sys,getopt,os.path,math
import crystallography as cr
import umd_processes_fast as umdpf

AMU_A2FS2 = 103.6426966         #1 amu A^2/fs^2 in eV
EVA3_GPA = 160.2176634          #1 eV/A^3 in GPa
SAME = 2.0e-5                   #A : positions equal to the 5 decimals of the OUTCAR
OFF = 4.0                       #a run continues the former one when the kinetic energy of its first move is within this factor of EKIN

def junction_move(MyCrystal,oldpos):#Move of the atoms from oldpos to the current positions, by the nearest image : the largest one (A) and
    #sum of m d^2 / 2 (eV fs^2 ; divided by the square of the time step, the kinetic energy of the move)
    largest = 0.0
    md2 = 0.0
    for jatom in range(MyCrystal.natom):
        dcart = [MyCrystal.atoms[jatom].xcart[ii] - oldpos[jatom].xcart[ii] for ii in range(3)]
        dred = [sum(MyCrystal.gprimd[ii][jj]*dcart[jj] for jj in range(3)) for ii in range(3)]
        dred = [x - round(x) for x in dred]
        d2 = sum(sum(dred[jj]*MyCrystal.rprimd[jj][ii] for jj in range(3))**2 for ii in range(3))
        largest = max(largest,d2)
        md2 += 0.5*AMU_A2FS2*MyCrystal.masses[MyCrystal.typat[jatom]]*d2
    return(math.sqrt(largest),md2)

def follow_cell(MyCrystal,oldpos,oldcell,oldgprimd):#The cell changed since the last step (NPT) : the positions of that step, oldpos, are carried into the
    #current cell at the same reduced coordinates, so that the move of an atom is the change of its reduced coordinates in the current cell, without the
    #move of the box. Returns the shift of each atom (former - carried positions), which the unwrapped positions do not follow
    shift = []
    for jatom in range(MyCrystal.natom):
        xcart = oldpos[jatom].xcart
        xred = [sum(oldgprimd[ii][jj]*xcart[jj] for jj in range(3)) for ii in range(3)]
        shift.append([sum(xred[jj]*(oldcell[jj][ii]-MyCrystal.rprimd[jj][ii]) for jj in range(3)) for ii in range(3)])
        oldpos[jatom].xcart = [xcart[ii]-shift[jatom][ii] for ii in range(3)]
    return(shift)

def read_line(ff,cut):#The next line of the OUTCAR, '' at its end. A job stopped while VASP wrote its OUTCAR leaves a last line without its end of
    #line : this line is cut (appended to cut) and read as the end of the file, so that no test of the parser sees a part of a line, nor a number
    #cut between two digits. A complete OUTCAR may also end without an end of line, on a line of blanks : that line is not cut.
    line = ff.readline()
    if line.endswith('\n'):
        return(line)
    if line.strip():
        cut.append(line)
    return('')

def read_outcar(FileName,InitialStep,SkipStep):
    #An OUTCAR may hold several runs, one after the other (restarts written into the same file), each with its own POTIM : the time of a
    #snapshot is the sum of the time steps before it, its velocities the move from the former step over the time step of that move. The
    #first step of a run that starts again from the last positions of the former run is not written twice. Without stress in the file
    #(ISIF = 0, the default of VASP for molecular dynamics) the Pressure, the StressTensor and the Enthalpy are 0. When the cell changes (NPT) each move
    #of an atom is the change of its reduced coordinates in the cell of the step : neither the unwrapped positions nor the velocities hold
    #the move of the box (as in the parsers of LAMMPS, CP2K, CASTEP and ABINIT).
    #read poscar file
    print ('Reading outcar file ',FileName,' from initial step ',InitialStep,' writing every ',SkipStep)
    switch = False
    flagrprimd = -1
    iatom = -1    
    istep = 0
    positionsread = False         #True once the positions of the current ionic step have been read ; on-the-fly ML learning steps print them twice (ML and DFT blocks)
    MyCrystal = cr.Lattice()
    newfile = FileName + '.umd.dat'
    nf = open(newfile,'w')
    nf.close()
    atomictype = 0
    CurrentTime = 0.0
    TimeStep = 0.0              #POTIM of the current run
    StepTime = 0.0              #time step of the move into the step being read (POTIM of the run that made the move)
    timebase = 0.0              #the time of a step is timebase + (istep - stepbase)*basetime, so that a run with one time step keeps
    stepbase = InitialStep      #the times istep*POTIM of the former versions of the parser
    basetime = None
    lasttime = 0.0              #time of the last snapshot written
    nwritten = 0
    nrun = 0                    #runs found in the file
    junction = False            #True until the first complete step of a run that follows another one
    newrun = False              #True until the first step written of such a run
    formertime = 0.0            #POTIM of the former run
    constantfrom = 0            #first step of the last run that has another POTIM than the run before it
    lastpos = None              #positions of the last complete step
    lastcell = None             #cell of the last complete step, and its gprimd
    lastgprimd = None
    nostress = 0                #steps without stress
    stepstress = True           #False for a step without stress
    steptimes = []              #[time step, number of steps from -i on, first step] of each stretch of the file with one time step
    notes = []
    flagscalee = -1
    cut = []                    #the last line of the file, when it is cut
    stepopen = False            #True from the first line of an ionic step (its first SCF iteration, or its stress or positions) to its ETOTAL
    with open(FileName,'r') as ff:
        while True:
            line = read_line(ff,[])
            if not line: break
            line=line.strip()
            entry=line.split()
            if (len(entry)>0):
                if (entry[0]=='ions'):          #determine how many atoms
                    jatom = 0
                    MyCrystal.natom = 0
                    MyCrystal.ntypat = len(entry)-4
                    MyCrystal.types = [0 for _ in range(MyCrystal.ntypat)]
                    for ii in range(len(entry)-4):
                        MyCrystal.natom = MyCrystal.natom + int(entry[4+ii])
                        MyCrystal.types[ii] = int(entry[4+ii])
                    
                    MyCrystal.typat = [0 for _ in range (MyCrystal.natom)]
                    for ii in range(len(entry)-4):
                        atomictype += 1
                        for jj in range(int(entry[4+ii])):
                            MyCrystal.typat[jatom] = atomictype-1
                            jatom = jatom + 1
                    MyCrystal.atoms = [cr.Atom() for _ in range(MyCrystal.natom)]
                    oldpos = [cr.Atom() for _ in range(MyCrystal.natom)]     #set to the first positions read, in the atomic-positions block
                    MyCrystal.elements = ['X' for _ in range(MyCrystal.ntypat)]
                    MyCrystal.masses = [0.0 for _ in range(MyCrystal.ntypat)]
                    MyCrystal.zelec = [0.0 for _ in range(MyCrystal.ntypat)]
                    MyCrystal.stress = [0.0 for _ in range(6)]
                    phase = [[0.0,0.0,0.0] for _ in range(MyCrystal.natom)]
                    diffcoords = [[0.0,0.0,0.0] for _ in range(MyCrystal.natom)]
                    MyCrystal.magnetization = 0.0
                    print ('Total number of atoms = ',len(diffcoords))
                    break
    ff.close()
    flagmass = 0
    flagtitle = 0
    atn = ''
    ats = ''
    atno = ''
    with open(FileName,'r') as ff:
        while True:
            line = read_line(ff,[])
            if not line: break
            line=line.strip()
            entry=line.split()
            if (len(entry)>0):
                if (len(entry)>1):
                    if entry[1] == 'Iteration':
                        break
                if (entry[0]=='POTCAR:'):
                    if (flagtitle < MyCrystal.ntypat) :
                        MyCrystal.elements[flagtitle] = entry[2].split('_')[0]
                        (atn,ats,atno,MyCrystal.masses[flagtitle])=cr.Elements2rest(MyCrystal.elements[flagtitle])
                        print ('element ',flagtitle,' is ',MyCrystal.elements[flagtitle],' with atomic number ',atno,' and mass ',MyCrystal.masses[flagtitle])
                        flagtitle += 1
                if (entry[0]=='POMASS'):
                    if flagmass < MyCrystal.ntypat:

                        MyCrystal.masses[flagmass] = float(entry[2][:-1])
                        MyCrystal.zelec[flagmass] = float(entry[5])
                        flagmass += 1

                if (entry[0]=='NELECT'):
                    MyCrystal.noelectrons = float(entry[2])
                if (entry[0]=='SCALEE'):
                    MyCrystal.lambda_ThermoInt = float(entry[2])



    ff.close()
    umdpf.print_header(FileName,MyCrystal,'VASP : the UMD file originated from a VASP ab initio molecular dynamics simulation')
    with open(FileName,'r') as ff:
        while True:
            line = read_line(ff,cut)
            if not line: break
            line=line.strip()
            entry=line.split()
            if (len(entry) == 6):
                if (entry[4] == 'magnetization'):
                    MyCrystal.magnetization = float(entry[5])
            if len(entry) > 0:
                #reading the unit cell: checked on every line (not just within an ionic step's
                #-STRESS...ETOTAL window), because for NPT runs VASP reports the updated cell for
                #the next step via 'VOLUME and BASIS-vectors are now :' in between ionic steps,
                #using the same 'direct lattice vectors' 3-row table as the per-step SCF section
                if (flagrprimd>-1):
                    MyCrystal.rprimd[flagrprimd][0]=float(entry[0].split(',')[0])
                    MyCrystal.rprimd[flagrprimd][1]=float(entry[1].split(',')[0])
                    MyCrystal.rprimd[flagrprimd][2]=float(entry[2].split(')')[0])
                    MyCrystal.acell[flagrprimd]=math.sqrt(MyCrystal.rprimd[flagrprimd][0]*MyCrystal.rprimd[flagrprimd][0] + MyCrystal.rprimd[flagrprimd][1]*MyCrystal.rprimd[flagrprimd][1] + MyCrystal.rprimd[flagrprimd][2]*MyCrystal.rprimd[flagrprimd][2])
                    flagrprimd = flagrprimd+1
                if (flagrprimd == 3):
                    MyCrystal.gprimd = MyCrystal.makegprimd()
                    MyCrystal.density = MyCrystal.getdensity()
                    flagrprimd = -1
                if (entry[0]=='direct'):
                    flagrprimd = flagrprimd + 1
                if len(entry) > 1 and (entry[1] == 'Iteration' or entry[1] == 'Ionic'):    #an SCF iteration, or the head of an ionic step (VASP 6)
                    stepopen = True
                if entry[0][:5] == 'vasp.' and entry[0][5:6].isdigit():        #first line of the output of a run
                    nrun += 1
                    stepopen = False
                    if nrun > 1:
                        #the former run may have stopped in the middle of a step, also of its positions : back to the last complete step
                        if lastpos is not None:
                            for jatom in range(MyCrystal.natom):
                                MyCrystal.atoms[jatom].xcart = lastpos[jatom]
                            junction = True
                        switch = False
                        positionsread = False
                        iatom = -1
                        flagrprimd = -1
                        flagscalee = -1
                        formertime = TimeStep
                        newrun = True
                if entry[0] == 'ions' and len(entry) > 4 and entry[1] == 'per' and nrun > 1:
                    if [int(x) for x in entry[4:]] != MyCrystal.types:
                        print('Error. Run',nrun,'of the file has other atoms (ions per type',' '.join(entry[4:]),') than the first run (',
                              ' '.join(str(x) for x in MyCrystal.types),'). Parse the runs separately.')
                        sys.exit(1)
                #POTIM : the line of the list of parameters (every version of VASP), or the copy of the INCAR (VASP 6)
                if entry[0] == 'POTIM' and len(entry) > 2 and entry[1] == '=' and (len(entry) == 3 or 'time-step' in entry):
                    try:
                        TimeStep = float(entry[2])
                    except ValueError:
                        pass
                    if StepTime == 0.0:
                        StepTime = TimeStep
            if(switch==False):
                if len(entry) >= 9 and entry[4] == '=-STRESS':
                    switch = True
                elif len(entry) >= 9 and entry[3] == '=-STRESS':
                    switch = True
                elif len(entry) >= 2 and entry[0] == 'POSITION' and entry[1] == 'TOTAL-FORCE':
                    #no stress before the positions (ISIF = 0) : the step starts here
                    switch = True
                    stepstress = False
                    MyCrystal.stress = [0.0 for _ in range(6)]
                    MyCrystal.pressure = 0.0
                else:
                    continue
            if (switch==True and len(entry)>0):
#                jatom = 0
                if (entry[0]=='Total+kin.'):            #reading stress tensor, corrected for the internal kinetic pressure (the term contains it itself0
                    for ii in range(6):
                        MyCrystal.stress[ii]=float(entry[ii+1])/10.0            #transforms from kbars into GPa
                    MyCrystal.pressure = (float(entry[1])+float(entry[2])+float(entry[3]))/30.0 #transforms also from kbars into GPa
                if entry[0] == 'ML' and entry[3] == 'entropy=':#reading Kohn-Sham energy, contains all the electronic energy without the electronic entropy
#                        MyCrystal.internalenergy=float(entry[3])  #this leads only part of the internal energy, one should add the kinetic energy of ions
                                                                  #the variance of {this energy + kinetic energy of ions}  yields Cv
                    flagscalee += 1
                    MyCrystal.ML = 1
                    if MyCrystal.lambda_ThermoInt < 1.0:
                        if flagscalee == 0:
                            MyCrystal.internalenergy = float(entry[4])
                        else:
                            flagscalee = -1
                    else:
                        MyCrystal.internalenergy = float(entry[4])
                elif entry[0] == 'energy' and entry[2] == 'entropy=':#reading Kohn-Sham energy, contains all the electronic energy without the electronic entropy
                                #MyCrystal.internalenergy=float(entry[3])  #this leads only part of the internal energy, one should add the kinetic energy of ions
                                #the variance of {this energy + kinetic energy of ions}  yields Cv
                    flagscalee += 1
                    MyCrystal.ML = 0
                    if MyCrystal.lambda_ThermoInt < 1.0:
                        if flagscalee == 0:
                            MyCrystal.internalenergy = float(entry[3])
                        else:
                            flagscalee = -1
                    else:
                        MyCrystal.internalenergy = float(entry[3])
                if (entry[0]=='%'):
                    if (entry[1]=='ion-electron'):   #the term T*Sel in the formula F = E - T*Sel, with F = Kohn-Sham energy and E = Kohn-Sham energy without the electronic entropy 
                        MyCrystal.electronicentropy=MyCrystal.internalenergy - float(entry[4])
                        MyCrystal.freeenergy = float(entry[4])
                        #TotalElectronicEnergy : the free energy TOTEN, unscaled (/SCALEE) for the thermodynamic integration
                        MyCrystal.toten = float(entry[4])/MyCrystal.lambda_ThermoInt if MyCrystal.lambda_ThermoInt > 0.0 else float(entry[4])
                if (entry[0] == 'magnetization'):       #reading magnetization of individual atoms

                    line = read_line(ff,cut)
                    line = read_line(ff,cut)
                    line = read_line(ff,cut)
                    for ii in range(MyCrystal.natom):
                        line = read_line(ff,cut)
                        line=line.strip()
                        entry=line.split()
                        if len(entry) == 0: break               #file cut in the table
                        MyCrystal.atoms[ii].magnet = float(entry[len(entry)-1])
                    continue                                    #entry holds a line of the table (none when the file ends in it)

                if line == 'total charge':           #reading the atomi charges
                    line = read_line(ff,cut)
                    line = read_line(ff,cut)
                    line = read_line(ff,cut)
                    for ii in range(MyCrystal.natom):
                        line = read_line(ff,cut)
                        line=line.strip()
                        entry=line.split()
                        if len(entry) == 0: break               #file cut in the table
                        MyCrystal.atoms[ii].charge = float(entry[len(entry)-1])
                    continue
                if (entry[0] == 'kinetic'):               #reading kinetic energy of ions
                    if (len(entry) > 2):
                        if (entry[2] == 'EKIN'):
                            MyCrystal.kineticenergy = float(entry[4])
                            MyCrystal.internalenergy = MyCrystal.internalenergy + MyCrystal.kineticenergy
                if (entry[0] == 'total'):               #reading energy
                                                        #KS energy + thermostat + ion-kinetic terms
                                                        #used to check the drift in energy over a simulation 
                    if (len(entry) > 2):
                        if (entry[2] == 'ETOTAL'):
                            MyCrystal.energywithdrift = float(entry[4])
                            #ETOTAL is the last value we want to take in the umd, so we can put the switch off and increase the counter of steps
                            #Once istep >= InitialStep, we can compute the velocities, diffcoord etc. and print the umd
                            switch = False
                            stepopen = False
                            positionsread = False
                            if StepTime == 0.0:
                                print('Error. No time step (POTIM) found in',FileName,'before its first ionic step')
                                sys.exit(1)
                            nomove = False
                            if nrun == 0:
                                nrun = 1
                            if lastcell is not None and MyCrystal.rprimd != lastcell:
                                shift = follow_cell(MyCrystal,oldpos,lastcell,lastgprimd)
                                if istep >= InitialStep:        #from the first snapshot on
                                    for jatom in range(MyCrystal.natom):
                                        for ii in range(3):
                                            phase[jatom][ii] += shift[jatom][ii]
                            lastcell = [list(vector) for vector in MyCrystal.rprimd]
                            lastgprimd = MyCrystal.gprimd
                            if junction:
                                #first complete step of a run that follows another one : does it continue it ?
                                junction = False
                                (largest,md2) = junction_move(MyCrystal,oldpos)
                                if largest < SAME:
                                    #the run starts again from the positions of the last step of the former run : not written twice
                                    notes.append('Run ' + str(nrun) + ' starts again from the positions of step ' + str(istep) + ', the last complete step of the former run : its first step is left out, and step ' + str(istep+1) + ' is its second step.')
                                    StepTime = TimeStep
                                    stepstress = True
                                    lastpos = [MyCrystal.atoms[jatom].xcart for jatom in range(MyCrystal.natom)]
                                    continue
                                ratio = md2/(StepTime*StepTime*MyCrystal.kineticenergy) if MyCrystal.kineticenergy > 0.0 else 1.0
                                if 1.0/OFF < ratio < OFF:
                                    notes.append('Run ' + str(nrun) + ' continues the former run : its first step is step ' + str(istep+1) + ', one time step of ' + str(StepTime) + ' fs after step ' + str(istep) + ' (kinetic energy of this move / EKIN = ' + str(round(ratio,3)) + ').')
                                else:
                                    nomove = True
                                    notes.append('WARNING. Run ' + str(nrun) + ' does not continue the former run : from step ' + str(istep) + ' to its first step (step ' + str(istep+1) + ') the atoms move by up to ' + str(round(largest,3)) + ' A, with a kinetic energy of ' + str(round(ratio,3)) + ' times EKIN. The velocities of this snapshot are set to 0 and the atoms are followed by the nearest image. Check that the runs belong together, or parse them separately.')
                            istep = istep + 1
                            #Enthalpy = InternalEnergy + P V, 0 without stress as the Pressure (the same in every parser)
                            MyCrystal.enthalpy = MyCrystal.internalenergy + MyCrystal.pressure*MyCrystal.makevolume()/EVA3_GPA if stepstress else 0.0
                            if not stepstress:
                                nostress += 1
                                stepstress = True
                            lastpos = [MyCrystal.atoms[jatom].xcart for jatom in range(MyCrystal.natom)]
                            if newrun:
                                newrun = False
                                if TimeStep != formertime:
                                    constantfrom = istep
                            if istep >= InitialStep:
                                #the move into the first snapshot of -i (time 0) does not count
                                movetime = TimeStep if (istep == InitialStep and InitialStep > 0) else StepTime
                                if movetime != basetime:        #first step, or another time step : the times go on from the former step
                                    timebase = CurrentTime
                                    stepbase = max(istep-1,InitialStep)
                                    basetime = movetime
                                    steptimes.append([movetime,0,istep])
                                CurrentTime = timebase + (istep-stepbase)*basetime
                                steptimes[-1][1] += 1
                                #the unwrapping is done at every MD step, also those not written (-s SkipStep), so that no jump across a cell face is missed
                                for jatom in range(MyCrystal.natom):
                                    #minimum-image unwrapping done in reduced coordinates, so that it is valid for non-orthogonal cells:
                                    #a jump across a cell face is an integer change of the reduced displacement along that lattice vector
                                    dcart = [MyCrystal.atoms[jatom].xcart[ii] - oldpos[jatom].xcart[ii] for ii in range(3)]
                                    addphase = [0.0, 0.0, 0.0]
                                    for ii in range(3):
                                        dred = 0.0
                                        for jj in range(3):
                                            dred += MyCrystal.gprimd[ii][jj]*dcart[jj]
                                        addphase[ii] = -float(round(dred))
                                    addphase_cart = [0.0, 0.0, 0.0]
                                    for ii in range(3):
                                        for jj in range(3):
                                            addphase_cart[ii] += addphase[jj] * MyCrystal.rprimd[jj][ii]
                                        phase[jatom][ii] += addphase_cart[ii]
                                    for ii in range(3):
                                        MyCrystal.atoms[jatom].vels[ii] = 0.0 if nomove else (MyCrystal.atoms[jatom].xcart[ii] - oldpos[jatom].xcart[ii] + addphase_cart[ii]) / StepTime
                            if istep >= InitialStep and (istep - InitialStep) % SkipStep == 0:
                                for jatom in range(MyCrystal.natom):
                                    for ii in range(3):
                                        diffcoords[jatom][ii] = MyCrystal.atoms[jatom].xcart[ii] + phase[jatom][ii]
                                        for jj in range(3):
                                            MyCrystal.atoms[jatom].xred[ii] = MyCrystal.atoms[jatom].xred[ii] + MyCrystal.gprimd[ii][jj]*MyCrystal.atoms[jatom].xcart[jj]
                                        MyCrystal.atoms[jatom].xred[ii] -= math.floor(MyCrystal.atoms[jatom].xred[ii])
                                #the timestep written in the UMD file is the time between two written snapshots, as expected by the analysis scripts
                                umdpf.print_snapshots(FileName,MyCrystal,TimeStep*SkipStep,CurrentTime,diffcoords)
                                lasttime = CurrentTime
                                nwritten += 1
                            StepTime = TimeStep                     #the next move is made by the current run
                if (entry[0]=='kin.'):          #reading the temperature
                    if len(entry) == 7:
                        MyCrystal.temperature = float(entry[5])
                    elif len(entry) == 6:
                        mixedtemp = entry[4]
                        MyCrystal.temperature = float(mixedtemp[-8:])
                    else:
                        print('defect on the temperature line',entry)
                if (iatom>-1):                  #reading the atomic positions
                    try:
                        numbers = [float(entry[ii]) for ii in range(6)]
                    except (ValueError,IndexError):
                        #a run stopped while it wrote its positions : the step is not complete, and is left at the first line of the next run
                        iatom = -1
                        switch = False
                        continue
                    MyCrystal.atoms[iatom].xred = [0.0,0.0,0.0]
                    MyCrystal.atoms[iatom].vels = [0.0,0.0,0.0]
                    if not positionsread:       #the previous positions are kept only at the first positions block of the ionic step
                        oldpos[iatom].xcart = MyCrystal.atoms[iatom].xcart
                    MyCrystal.atoms[iatom].xcart = numbers[0:3]
                    if istep == 0:              #first ionic step: there is no previous position, so take the current one (no phase, zero velocity)
                        oldpos[iatom].xcart = list(MyCrystal.atoms[iatom].xcart)
                    MyCrystal.atoms[iatom].forces = numbers[3:6]
                    iatom = iatom + 1
                    if (iatom==MyCrystal.natom):
                        iatom = -1
                        positionsread = True
                if (entry[0]=='POSITION'):
                    line = read_line(ff,cut)
                    iatom = 0
    #what the user should know about the file
    if nrun > 1:
        print('The file holds',nrun,'runs, one after the other.')
    for note in notes:
        print(note)
    #a job stopped while VASP wrote : the step it was writing is not complete, and is left out
    inrun = ' (run ' + str(nrun) + ' of the file)' if nrun > 1 else ''
    if (switch or stepopen) and cut:
        print('The file ends in the middle of a line of ionic step ' + str(istep+1) + inrun + ' : the job stopped while VASP wrote it, and this step is left out.')
    elif switch or stepopen:
        print('The file ends in the middle of ionic step ' + str(istep+1) + inrun + ' : this step is left out.')
    elif cut:
        where = 'after ionic step ' + str(istep) + ', the last complete one' if istep > 0 else 'before its first ionic step'
        print('The file ends in the middle of a line, ' + where + ' : the job stopped while VASP wrote it.')
    if istep == 0:
        print('WARNING. No complete ionic step found in',FileName,': the UMD file has no snapshot.')
    elif nwritten == 0:
        print('WARNING. No snapshot written : the file has',istep,'complete ionic steps, fewer than -i',InitialStep)
    if nostress == istep and istep > 0:
        print('No stress in the OUTCAR (ISIF = 0) : Pressure, StressTensor and Enthalpy are 0 in every snapshot. Run VASP with ISIF = 2 to have them.')
    elif nostress > 0:
        print('No stress in',nostress,'of the',istep,'steps (ISIF = 0 in some runs) : Pressure, StressTensor and Enthalpy are 0 in their snapshots.')
    if len(steptimes) > 1:
        print('WARNING. The time step changes along the file :')
        for (dt,n,first) in steptimes:
            print('   ',n,'steps of',dt,'fs, from step',first)
        print('    The times of the UMD file follow them, but the analyses in time (MSD, vibrations, viscosity, lifetimes) need one time step :')
        print('    for the',istep-constantfrom+1,'steps of',TimeStep,'fs alone, parse again with -i',constantfrom)
    return(lasttime,TimeStep,nwritten,len(steptimes))



def main(argv):
    OUTCARname='OUTCAR'
    Nsteps = 1
    InitialStep = 0
    CurrentTime = 0.0
    TimeStep = 0.0
    SkipStep = 1
    string = ''
    umdpf.headerumd()
    try:
        opts, arg = getopt.getopt(argv,"hf:i:s:",["fOUTCARfile","iInitialStep","sSkipStep"])
    except getopt.GetoptError:
        print ('VaspParser.py -f <OUTCAR_filename> -i <InitialStep> -s <SkipStep>')
        sys.exit(2)
    for opt, arg in opts:
        if opt == '-h':
            print('VaspParser.py program to translate VASP outcar files into UMD ascii format file')
            print("Current version takes into account the machine learning simulations within VASP,")
            print("runs without stress (ISIF = 0 : Pressure, StressTensor and Enthalpy are then 0) and files that hold several runs")
            print("one after the other (restarts), each with its own time step. With a changing cell (NPT) the atoms do not move with the box :")
            print("each move is the change of the reduced coordinates in the cell of the step. Enthalpy = InternalEnergy + P V.")
            print ('VaspParser.py -f <OUTCAR_filename> -i <InitialStep> -s <SkipStep>')
            print ('   default values: -f OUTCAR -i 0 -s 1')
            sys.exit()
        elif opt in ("-f", "--fOUTCARfile"):
            OUTCARname = str(arg)
        elif opt in ("-i", "--iInitialStep"):
            InitialStep = int(arg)
        elif opt in ("-s", "--iSkipStep"):
            SkipStep = int(arg)
    if (os.path.isfile(OUTCARname)):
        (CurrentTime,TimeStep,nwritten,ntimesteps) = read_outcar(OUTCARname,InitialStep,SkipStep)
        if ntimesteps > 1:
            string = 'Total simulation time ' + str(CurrentTime) + ' fs, ' + str(nwritten) + ' snapshots written.'
        else:
            string = 'Total simulation time ' + str(CurrentTime) + ' fs, done in ' + str(int(CurrentTime/TimeStep)) + ' steps of ' + str(TimeStep) + ' fs each.'
        print(string)
    else:
        print('Error. The OUTCAR file',OUTCARname,'does not exist')
        sys.exit(1)                     #an error : a batch conversion counts the file as failed

 

if __name__ == "__main__":
   main(sys.argv[1:])


