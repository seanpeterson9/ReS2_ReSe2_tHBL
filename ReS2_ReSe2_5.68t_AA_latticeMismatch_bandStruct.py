from matplotlib import pyplot as plt
import numpy as np

def rotateCoords(phi,a):
    a_rot = np.zeros(3)
    a_rot[0] = (a[0]*np.cos(phi) - a[1]*np.sin(phi))
    a_rot[1] = (a[0]*np.sin(phi) + a[1]*np.cos(phi))
    """
    if a_rot[0] < 1:
        a_rot[1] = np.sign(a_rot[0])*a_rot[1]
        a_rot[0] = np.abs(a_rot[0])
    """
    a_rot[2] = a[2]
    return a_rot

def reflectCoords(vec):
    tmp = np.zeros(vec.shape)
    for i in range(0,len(tmp[:,0])):
        tmp[i][0] = vec[i][1]
        tmp[i][1] = vec[i][0]
        tmp[i][2] = vec[i][2]
    return tmp

def getInterlayerDistance(file):
    bulkConfig = nlread(file)[-2]
    fractional_coordinates = np.array(bulkConfig.fractionalCoordinates())
    primVecs = bulkConfig.primitiveVectors()
    c = primVecs[2][2].inUnitsOf(Angstrom)
    elements = np.array(bulkConfig.elements())
    
    d1_avg = np.sum(fractional_coordinates[:,2][(elements == Rhenium) & (fractional_coordinates[:,2] < .5)])/len(fractional_coordinates[:,2][(elements == Rhenium) & (fractional_coordinates[:,2] < .5)])
    d2_avg = np.sum(fractional_coordinates[:,2][(elements == Rhenium) & (fractional_coordinates[:,2] > .5)])/len(fractional_coordinates[:,2][(elements == Rhenium) & (fractional_coordinates[:,2] > .5)])

    return np.abs(d2_avg - d1_avg) * c, c

def modifyInterlayerDistance(d,fractional_coordinates,vector_c,elements):
    d1_avg = np.sum(fractional_coordinates[:,2][(elements == Rhenium) & (fractional_coordinates[:,2] < .5)])/len(fractional_coordinates[:,2][(elements == Rhenium) & (fractional_coordinates[:,2] < .5)])
    d2_avg = np.sum(fractional_coordinates[:,2][(elements == Rhenium) & (fractional_coordinates[:,2] > .5)])/len(fractional_coordinates[:,2][(elements == Rhenium) & (fractional_coordinates[:,2] > .5)])
    fractional_coordinates[:,2][fractional_coordinates[:,2] > .5] = fractional_coordinates[:,2][fractional_coordinates[:,2] > .5]-d2_avg+d1_avg+(d/vector_c[2])
    return fractional_coordinates

def fractionalToCartesian(fractional_coordinates,a_vec,b_vec,c_vec):
    cartesian_coordinates = np.zeros(fractional_coordinates.shape)
    for i in range(0,len(cartesian_coordinates)):
        cartesian_coordinates[i] = fractional_coordinates[i][0] * a_vec + fractional_coordinates[i][1] * b_vec + fractional_coordinates[i][2] * c_vec
    return cartesian_coordinates

def main(inFile_unRot,outFile,phi,N,plotBool = False):
    U_d = 2
    U_p = 1
    
    bulkConfig_unRot = nlread(inFile_unRot)[0]
    
    primVecs = bulkConfig_unRot.primitiveVectors()
    a_vec_unRot = primVecs[0]/Angstrom
    b_vec_unRot = primVecs[1]/Angstrom
    c_vec = primVecs[2]/Angstrom
    
    a_vec = rotateCoords(phi,a_vec_unRot)
    b_vec = rotateCoords(phi,b_vec_unRot)
    
    fc_unRot = np.array(bulkConfig_unRot.fractionalCoordinates())
    elements = np.array(bulkConfig_unRot.elements())
    
    d,c = getInterlayerDistance('ReS2_ReSe2_0t_latticeMatch_geomOpt_DFT+U_4.hdf5')
    print(d)
    
    fc_unRot = modifyInterlayerDistance(d,fc_unRot,c_vec,elements)
    cc_unRot = fractionalToCartesian(fc_unRot,a_vec_unRot,b_vec_unRot,c_vec)
    c_vec[2] = c
    cc = np.zeros(cc_unRot.shape)
    for i in range(0,len(cc_unRot)):
        cc[i] = rotateCoords(phi,cc_unRot[i])
    
    cc[:,2] = cc[:,2] - np.sum(cc[:,2]/len(cc)) + c_vec[2]/2.
    
    #cc = reflectCoords(cc)
    #tmp = cc[:,0]
    #cc[:,0] = cc[:,1]
    #cc[:,1] = tmp
    if plotBool:
        plt.scatter(cc_unRot[:,0],cc_unRot[:,1],c = 'red')
        plt.plot([0,a_vec_unRot[0],a_vec_unRot[0]+b_vec_unRot[0],b_vec_unRot[0],0],[0,a_vec_unRot[1],a_vec_unRot[1]+b_vec_unRot[1],b_vec_unRot[1],0],c = 'red')
        
        plt.scatter(cc[:,0],cc[:,1],c = 'blue')
        plt.plot([0,a_vec[0],a_vec[0]+b_vec[0],b_vec[0],0],[0,a_vec[1],a_vec[1]+b_vec[1],b_vec[1],0],c = 'blue')
        plt.show()
        
        print(len(elements))
        print(a_vec_unRot)
        print(b_vec_unRot)
        print(' ')
        print(a_vec)
        print(b_vec)
        print(c_vec)
        
        print(np.sum(cc[:,2]/len(cc)))
    
    #cc = cc - b_vec
    
    #lattice = Hexagonal(np.sqrt(a_vec[0]**2 + a_vec[1]**2)*Angstrom,c_vec[2]*Angstrom)
    lattice = UnitCell(a_vec_unRot*Angstrom,b_vec_unRot*Angstrom,c_vec*Angstrom)
    bulkConfig = BulkConfiguration(bravais_lattice = lattice,elements = elements,cartesian_coordinates = cc_unRot*Angstrom)
    if plotBool:
        print(bulkConfig.primitiveVectors())
        print(bulkConfig.fractionalCoordinates())
        cc = np.array(bulkConfig.cartesianCoordinates())
        a_vec = bulkConfig.primitiveVectors()[0]
        b_vec = bulkConfig.primitiveVectors()[1]
        c_vec = bulkConfig.primitiveVectors()[2]
        plt.scatter(cc[:,0],cc[:,1],c = 'blue')
        plt.plot([0,a_vec[0],a_vec[0]+b_vec[0],b_vec[0],0],[0,a_vec[1],a_vec[1]+b_vec[1],b_vec[1],0],c = 'blue')
        plt.show()
    
    k_point_sampling = MonkhorstPackGrid(na=N,nb=N)
    numerical_accuracy_parameters = NumericalAccuracyParameters(density_mesh_cutoff=45.0*Hartree,k_point_sampling=k_point_sampling)
    iteration_control_parameters = IterationControlParameters(tolerance=5e-5,max_steps=200)
    algorithm_parameters = AlgorithmParameters(density_matrix_method=DiagonalizationSolver(optimize_for_speed_over_memory=True))
    
    rhenium_3d = HydrogenOrbital(principal_quantum_number=3,angular_momentum = 2,radial_cutoff_radius = 4.984375*Angstrom,confinement_start_radius = 3.9875*Angstrom,charge = 7,confinement_strength = 12.5*Hartree,confinement_power = 2,radial_step_size = 0.001*Bohr)
    
    rhenium_4f = HydrogenOrbital(principal_quantum_number=4,angular_momentum = 3,radial_cutoff_radius = 4.98828125*Angstrom,confinement_start_radius = 3.990625*Angstrom,charge = 8,confinement_strength = 12.5*Hartree,confinement_power = 2,radial_step_size = 0.001*Bohr)
    
    rhenium_4f_0 = HydrogenOrbital(principal_quantum_number=4,angular_momentum = 3,radial_cutoff_radius = 3.265625*Angstrom,confinement_start_radius = 2.6125*Angstrom,charge = 9.6,confinement_strength = 12.5*Hartree,confinement_power = 2,radial_step_size = 0.001*Bohr)
    
    rhenium_5d = ConfinedOrbital(principal_quantum_number=5,angular_momentum = 2,radial_cutoff_radius = 3.73125*Angstrom,confinement_start_radius = 2.985*Angstrom,additional_charge = 0,confinement_strength = 12.5*Hartree,confinement_power = 2,radial_step_size = 0.001*Bohr)
    
    rhenium_5p = ConfinedOrbital(principal_quantum_number=5,angular_momentum = 1,radial_cutoff_radius = 2.55078125*Angstrom,confinement_start_radius = 2.040625*Angstrom,additional_charge = 0,confinement_strength = 12.5*Hartree,confinement_power = 2,radial_step_size = 0.001*Bohr)
    
    rhenium_5s = ConfinedOrbital(principal_quantum_number=5,angular_momentum = 0,radial_cutoff_radius = 2.07421875*Angstrom,confinement_start_radius = 1.659375*Angstrom,additional_charge = 0,confinement_strength = 12.5*Hartree,confinement_power = 2,radial_step_size = 0.001*Bohr)
    
    rhenium_6s = ConfinedOrbital(principal_quantum_number=6,angular_momentum = 0,radial_cutoff_radius = 2.93671875*Angstrom,confinement_start_radius = 2.349375*Angstrom,additional_charge = 0,confinement_strength = 12.5*Hartree,confinement_power = 2,radial_step_size = 0.001*Bohr)
    
    RheniumBasis = BasisSet(element=PeriodicTable.Rhenium,orbitals=[rhenium_5s,rhenium_5p,rhenium_6s,rhenium_5d,rhenium_4f,rhenium_3d,rhenium_4f_0],occupations=[2.0,6.0,2.0,5.0,0.0,0.0,0.0],hubbard_u=[0.0,0.0,0.0,U_d,0.0,0.0,0.0]*eV,dft_half_parameters=Automatic,filling_method=SphericalSymmetric,onsite_spin_orbit_split=[0.0,0.0,0.0,0.0,0.0,0.0,0.0]*eV,pseudopotential=NormConservingPseudoPotential("normconserving/sg15/gga/75_Re.upf",local_potential_cutoff_threshold=1e-06*Hartree,local_potential_cutoff_radius=6.0*Bohr))
    
    sulfur_2p = HydrogenOrbital(
    principal_quantum_number=2,
    angular_momentum=1,
    radial_cutoff_radius=3.614058*Angstrom,
    confinement_start_radius=2.8912464*Angstrom,
    charge=1.8,
    confinement_strength=12.5*Hartree,
    confinement_power=2,
    radial_step_size=0.001*Bohr,
    )
    
    sulfur_3d = ConfinedOrbital(
    principal_quantum_number=3,
    angular_momentum=2,
    radial_cutoff_radius=3.0546875*Angstrom,
    confinement_start_radius=2.44375*Angstrom,
    additional_charge=2,
    confinement_strength=12.5*Hartree,
    confinement_power=2,
    radial_step_size=0.001*Bohr,
    )
    
    sulfur_3p = ConfinedOrbital(
    principal_quantum_number=3,
    angular_momentum=1,
    radial_cutoff_radius=3.45312*Angstrom,
    confinement_start_radius=2.762496*Angstrom,
    additional_charge=0,
    confinement_strength=12.5*Hartree,
    confinement_power=2,
    radial_step_size=0.001*Bohr,
    )
    
    sulfur_3s = ConfinedOrbital(
    principal_quantum_number=3,
    angular_momentum=0,
    radial_cutoff_radius=2.70703125*Angstrom,
    confinement_start_radius=2.165625*Angstrom,
    additional_charge=0,
    confinement_strength=12.5*Hartree,
    confinement_power=2,
    radial_step_size=0.001*Bohr,
    )
    
    sulfur_3s_0 = ConfinedOrbital(
    principal_quantum_number=3,
    angular_momentum=0,
    radial_cutoff_radius=2.335937*Angstrom,
    confinement_start_radius=1.8687496*Angstrom,
    additional_charge=2,
    confinement_strength=12.5*Hartree,
    confinement_power=2,
    radial_step_size=0.001*Bohr,
    )
    
    sulfur_4f = HydrogenOrbital(
    principal_quantum_number=4,
    angular_momentum=3,
    radial_cutoff_radius=2.81542965*Angstrom,
    confinement_start_radius=2.25234372*Angstrom,
    charge=7,
    confinement_strength=12.5*Hartree,
    confinement_power=2,
    radial_step_size=0.001*Bohr,
    )
    
    SulfurBasis = BasisSet(
    element=PeriodicTable.Sulfur,
    orbitals=[sulfur_3s, sulfur_3p, sulfur_3d, sulfur_2p, sulfur_4f, sulfur_3s_0],
    occupations=[2.0, 4.0, 0.0, 0.0, 0.0, 0.0],
    hubbard_u=[0.0, U_p, 0.0, 0.0, 0.0, 0.0]*eV,
    dft_half_parameters=Automatic,
    filling_method=SphericalSymmetric,
    onsite_spin_orbit_split=[0.0, 0.0, 0.0, 0.0, 0.0, 0.0]*eV,
    pseudopotential=NormConservingPseudoPotential("normconserving/sg15/gga/16_S.upf", local_potential_cutoff_threshold=1e-06*Hartree, local_potential_cutoff_radius=6.0*Bohr),
    )
    
    selenium_2p = HydrogenOrbital(
    principal_quantum_number=2,
    angular_momentum=1,
    radial_cutoff_radius=4.34375*Angstrom,
    confinement_start_radius=3.475*Angstrom,
    charge=1.6,
    confinement_strength=12.5*Hartree,
    confinement_power=2,
    radial_step_size=0.001*Bohr,
    )
    
    selenium_3d = HydrogenOrbital(
    principal_quantum_number=3,
    angular_momentum=2,
    radial_cutoff_radius=3.077929645*Angstrom,
    confinement_start_radius=2.462343716*Angstrom,
    charge=4.3,
    confinement_strength=12.5*Hartree,
    confinement_power=2,
    radial_step_size=0.001*Bohr,
    )
    
    selenium_4f = HydrogenOrbital(
    principal_quantum_number=4,
    angular_momentum=3,
    radial_cutoff_radius=2.888671875*Angstrom,
    confinement_start_radius=2.3109375*Angstrom,
    charge=7.2,
    confinement_strength=12.5*Hartree,
    confinement_power=2,
    radial_step_size=0.001*Bohr,
    )
    
    selenium_4p = ConfinedOrbital(
    principal_quantum_number=4,
    angular_momentum=1,
    radial_cutoff_radius=3.62109375*Angstrom,
    confinement_start_radius=2.896875*Angstrom,
    additional_charge=0,
    confinement_strength=12.5*Hartree,
    confinement_power=2,
    radial_step_size=0.001*Bohr,
    )
    
    selenium_4s = ConfinedOrbital(
    principal_quantum_number=4,
    angular_momentum=0,
    radial_cutoff_radius=2.7617187*Angstrom,
    confinement_start_radius=2.20937496*Angstrom,
    additional_charge=0,
    confinement_strength=12.5*Hartree,
    confinement_power=2,
    radial_step_size=0.001*Bohr,
    )
    
    selenium_4s_0 = ConfinedOrbital(
    principal_quantum_number=4,
    angular_momentum=0,
    radial_cutoff_radius=2.41796875*Angstrom,
    confinement_start_radius=1.934375*Angstrom,
    additional_charge=2,
    confinement_strength=12.5*Hartree,
    confinement_power=2,
    radial_step_size=0.001*Bohr,
    )
    
    SeleniumBasis = BasisSet(
    element=PeriodicTable.Selenium,
    orbitals=[selenium_4s, selenium_4p, selenium_3d, selenium_2p, selenium_4f, selenium_4s_0],
    occupations=[2.0, 4.0, 0.0, 0.0, 0.0, 0.0],
    hubbard_u=[0.0, U_p, 0.0, 0.0, 0.0, 0.0]*eV,
    dft_half_parameters=Automatic,
    filling_method=SphericalSymmetric,
    onsite_spin_orbit_split=[0.0, 0.0, 0.0, 0.0, 0.0, 0.0]*eV,
    pseudopotential=NormConservingPseudoPotential("normconserving/sg15/gga/34_Se.upf", local_potential_cutoff_threshold=1e-06*Hartree, local_potential_cutoff_radius=6.0*Bohr),
    )
    
    basis_set = [BasisGGASG15.Selenium_Medium,BasisGGASG15.Sulfur_Medium,RheniumBasis]
    #basis_set = [SeleniumBasis,SulfurBasis,RheniumBasis]
    calculator = LCAOCalculator(basis_set=basis_set,numerical_accuracy_parameters=numerical_accuracy_parameters,iteration_control_parameters=iteration_control_parameters,algorithm_parameters=algorithm_parameters)
    
    #correction_extension = GrimmeDFTD3(exchange_correlation=GGA.PBE,maximum_neighbour_distance=30.0*Ang,include_three_body_term=False)
    #calculator = LCAOCalculator(numerical_accuracy_parameters=numerical_accuracy_parameters,iteration_control_parameters=iteration_control_parameters,correction_extension=correction_extension)
    bulkConfig.setCalculator(calculator)
    nlsave(outFile, bulkConfig)
    nlprint(bulkConfig)
    bandstructure = Bandstructure(configuration=bulkConfig,route=['G', 'X', 'C', 'Y', 'G'],points_per_segment=37,bands_above_fermi_level=All,method=Full)
    nlsave(outFile, bandstructure)
    

main('ReS2_ReSe2_5.68t_AA_latticeMismatch_unRot_DFT+U_4.hdf5','ReS2_ReSe2_5.68t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5',-np.pi/6.+np.pi/2,1,plotBool=False)
