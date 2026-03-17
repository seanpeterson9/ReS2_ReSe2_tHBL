from matplotlib import pyplot
import numpy as np

#ReS2_2Lh_bulkConfig = nlread('ReS2_2Lh.hdf5')[-2]
#ReSe2_1Lh_bulkConfig = nlread('ReSe2_1Lh_1.12eV.hdf5')[-2]
"""
ReS2_2Lh_bulkConfig = nlread('ReS2_2Lh.hdf5')[-2]
ReSe2_1Lh_bulkConfig = nlread('ReSe2_1Lh_1.12eV.hdf5')[-2]

lattice = ReS2_2Lh_bulkConfig.bravaisLattice()
fc = np.array(ReS2_2Lh_bulkConfig.fractionalCoordinates())
elements = np.array(ReS2_2Lh_bulkConfig.elements())

elements = elements[fc[:,2] > .5]
fc = fc[fc[:,2] > .5]

ReS2_2Lh_top_bulkConfig = BulkConfiguration(bravais_lattice=lattice,elements=elements,fractional_coordinates=fc)
"""

#Trying to create the ReS2 and ReSe2 bulkConfigs separate from each
# other from the 0 twist lattice-matched file
# so that I can use them to create tBL configs
#ReS2_ReSe2_0t_bulkConfig = nlread('ReS2_ReSe2_0t_latticeMatch_geomOpt.hdf5')[-2]
ReS2_ReSe2_0t_bulkConfig = nlread('ReS2_ReSe2_0t_latticeMatch_geomOpt_DFT+U_4.hdf5')[-2]
primVecs = ReS2_ReSe2_0t_bulkConfig.primitiveVectors()/Angstrom
fc_ReS2_ReSe2 = np.array(ReS2_ReSe2_0t_bulkConfig.fractionalCoordinates())
elements_ReS2_ReSe2 = np.array(ReS2_ReSe2_0t_bulkConfig.elements())

mask = fc_ReS2_ReSe2[:,2] > .5
fc_ReS2 = fc_ReS2_ReSe2[~mask]
fc_ReS2[:,2] = 2.*fc_ReS2[:,2]
fc_ReSe2 = fc_ReS2_ReSe2[mask]
half = np.zeros(fc_ReSe2.shape)
half[:,2] = .5
fc_ReSe2 = fc_ReSe2 - half
fc_ReSe2[:,2] = 2.*fc_ReSe2[:,2]

elements_ReS2 = elements_ReS2_ReSe2[~mask]
elements_ReSe2 = elements_ReS2_ReSe2[mask]

lattice = Hexagonal(np.sqrt(primVecs[0][0]**2+primVecs[0][1]**2)*Angstrom,.5*primVecs[2][2]*Angstrom)

ReS2_bulkConfig = BulkConfiguration(bravais_lattice=lattice,elements=elements_ReS2,fractional_coordinates=fc_ReS2)
ReSe2_bulkConfig = BulkConfiguration(bravais_lattice=lattice,elements=elements_ReSe2,fractional_coordinates=fc_ReSe2)

#ReS2_bulkConfig = nlread('ReS2_0t_latticeMatch.hdf5')[-1]
#ReSe2_bulkConfig = nlread('ReSe2_0t_latticeMatch.hdf5')[-1]

saveFile = False
dtheta = 1e-2
#theta = np.round(np.arange(2.57,2.577,dtheta),3)
#theta = np.round(np.arange(3.065,3.07,dtheta),3)
#theta = np.round(np.arange(4.013,4.022,dtheta),3)
#theta = np.round(np.arange(5.6,5.65,dtheta),2)
#theta = np.round(np.arange(8.9,9.1,dtheta),2)

#theta = np.round(np.arange(5.6,5.67,dtheta),2) #.002 strain
#theta = np.round(np.arange(6.57,6.59,dtheta),2) #.0025
#theta = np.round(np.arange(8.94,8.95,dtheta),2) #.005
#theta = np.round(np.arange(12.5,12.54,dtheta),2) #.002
#theta = np.round(np.arange(15.1,15.3,dtheta),2) #This needs 1272 atoms
#theta = np.round(np.arange(17.65,17.75,dtheta),3) #This needs 960 atoms
#theta = np.round(np.arange(19.76,19.78,dtheta),2) #.002

#theta = np.round(np.arange(19.745,19.755,dtheta),3)
#theta = np.round(np.arange(20.475,20.485,dtheta),3)


#theta = [6.401] #1500 atoms, DFT + U strain_max = .005 (non-hex)
#theta = [7.346] #1308 atoms, DFT + U strain_max = .005 (hexagonal)
#theta = [8.51] #984 atoms, DFT + U strain_max = .007 (hexagonal)
#theta = [9.18] #912 atoms, DFT + U strain_max = .009 (hexagonal)
#theta = [10.16] #708 atoms, DFT + U strain_max = .009 (hexagonal)
#theta = [11.18] #1596 atoms, DFT + U strain_max = .009 (non-hex)
#theta = [12.517] #480 atoms, DFT + U strain_max = .009 (hexagonal)
#theta = [13.901] #1212 atoms, DFT + U strain_max = .009 (hexagonal)
#theta = [14.11] #1536 atoms, DFT + U strain_max = .005 (hexagonal)
#theta = [16.098] #300 atoms, DFT + U strain_max = .009 (hexagonal)
#theta = [18.612] #912 atoms, DFT + U strain_max = .009 (hexagonal)
#theta = [20.48] #1308 atoms, DFT + U strain_max = .009 (hexagonal)

#non DFT + U optimized angles
"""
theta = [5.66] #1488 atoms, strain = 0.06277
theta = [6.57] #1272 atoms, strain = 0.11
theta = [8.94] #804 atoms, strain = 0.14

theta = [10.89] #552 atoms, strain = 0.27
theta = [12.53] #816 atoms

theta = [5.66,6.57,8.94,12.53]
"""
#lattice-matched optimized angles
#theta = [7.34] #1464 atoms
#theta = [9.43] #888 atoms
#theta = [13.17] #456 atoms
#theta = [15.18] #1032 atoms
#theta = [16.43] #1176 atoms
#theta = [17.90] #744 atoms
theta = [21.79] #168 atoms

#theta = [11.64] #1752 atoms
N = 168

for i in range(0,len(theta)):
    #interface_builder = InterfaceBuilder(ReS2_2Lh_top_bulkConfig,ReSe2_1Lh_bulkConfig,max_surface_area=2600*Angstrom**2,grid_density=(12,12),strain_max=0.009,angle_min=theta[i]*Degrees,angle_max=(theta[i]+2*dtheta)*Degrees,angle_delta=dtheta*Degrees)
    interface_builder = InterfaceBuilder(ReS2_bulkConfig,ReSe2_bulkConfig,max_surface_area=3000*Angstrom**2,grid_density=(12,12),strain_max=0.00001,angle_min=theta[i]*Degrees,angle_max=(theta[i]+2*dtheta)*Degrees,angle_delta=dtheta*Degrees)
    
    BestMatch = interface_builder.bestMatch(strain_method=StrainBoth)
    matches = interface_builder.matches(strain_method=StrainBoth)
    if len(matches) > 0:
        for j in range(0,len(matches)):
            try:
                tBL_config = matches[j].makeInterface()
                primVecs = tBL_config.primitiveVectors().inUnitsOf(Angstrom)
                A = np.sqrt(primVecs[0][0]**2 + primVecs[0][1]**2)
                B = np.sqrt(primVecs[1][0]**2 + primVecs[1][1]**2)
                C = primVecs[2][2]
                alpha = (180/np.pi)*np.arccos((primVecs[0][0]*primVecs[1][0]+primVecs[0][1]*primVecs[1][1])/(A*B))
                if np.abs(A-B) < 1e-8 and (np.round(alpha,6) == 60. or np.round(alpha,6) == 120.) and matches[j].numberOfAtoms() == N:
                    #if matches[j].numberOfAtoms() == N: #and 100*matches[j].meanAbsoluteStrain() < 0.32:
                    #outFile = 'ReS2_ReSe2_DFT+U_' + str(np.round(theta[i],3)) + 't_unRot.hdf5'
                    #outFile = 'ReS2_ReSe2_' + str(np.round(theta[i],3)) + 't_new_unRot.hdf5'
                    #outFile = 'ReS2_ReSe2_' + str(np.round(theta[i],3)) + 't_latticeMatch_geomOpt_unRot.hdf5'
                    outFile = 'ReS2_ReSe2_' + str(np.round(theta[i],3)) + 't_latticeMatch_geomOpt_unRot_DFT+U_4.hdf5'
                    print(theta[i],matches[j].numberOfAtoms(),100*matches[j].meanAbsoluteStrain(),np.abs(A - B),alpha,A,C)
                    if saveFile:
                        nlsave(outFile,tBL_config)
                    print(' ')
            except:
                print('something fucked up')
