# -*- coding: utf-8 -*-
# -------------------------------------------------------------
# Bulk Configuration
# -------------------------------------------------------------

import numpy as np

U = 2

# Set up lattice
lattice = Hexagonal(6.41877*Angstrom, 29.1501*Angstrom)

# Define elements
elements = np.array([Rhenium, Rhenium, Rhenium, Rhenium, Sulfur, Sulfur, Sulfur, Sulfur,
            Sulfur, Sulfur, Sulfur, Sulfur])

# Define coordinates
fractional_coordinates = np.array([[ 0.865086056685,  0.670016629273,  0.395737574588],
                          [ 0.741538296039,  0.171472747418,  0.39957849737 ],
                          [ 0.290493409731,  0.122757242836,  0.397034058094],
                          [ 0.31625037207 ,  0.718664263386,  0.398135764008],
                          [ 0.118706894391,  0.335530835627,  0.356958239168],
                          [ 0.65825262274 ,  0.842552109683,  0.35104842966 ],
                          [ 0.948686646319, -0.000460361505,  0.444018315208],
                          [ 0.988338209024,  0.498012892949,  0.450993612006],
                          [ 0.487670688025,  0.50573734638 ,  0.438371053056],
                          [ 0.158497771762,  0.836763219803,  0.337914305104],
                          [ 0.448283969155,  0.004698959278,  0.457164867731],
                          [ 0.618804868527,  0.342709099092,  0.344264774515]])

Re_mask = elements == Rhenium
fractional_coordinates[:,0] = (fractional_coordinates[:,0] - fractional_coordinates[Re_mask][0][0]) % 1
fractional_coordinates[:,1] = (fractional_coordinates[:,1] - fractional_coordinates[Re_mask][0][1]) % 1

# Set up configuration
bulk_configuration = BulkConfiguration(
    bravais_lattice=lattice,
    elements=elements,
    fractional_coordinates=fractional_coordinates
    )
"""
rhenium_3d = HydrogenOrbital(principal_quantum_number=3,angular_momentum = 2,radial_cutoff_radius = 4.984375*Angstrom,confinement_start_radius = 3.9875*Angstrom,charge = 7,confinement_strength = 12.5*Hartree,confinement_power = 2,radial_step_size = 0.001*Bohr)

rhenium_4f = HydrogenOrbital(principal_quantum_number=4,angular_momentum = 3,radial_cutoff_radius = 4.98828125*Angstrom,confinement_start_radius = 3.990625*Angstrom,charge = 8,confinement_strength = 12.5*Hartree,confinement_power = 2,radial_step_size = 0.001*Bohr)

rhenium_4f_0 = HydrogenOrbital(principal_quantum_number=4,angular_momentum = 3,radial_cutoff_radius = 3.265625*Angstrom,confinement_start_radius = 2.6125*Angstrom,charge = 9.6,confinement_strength = 12.5*Hartree,confinement_power = 2,radial_step_size = 0.001*Bohr)

rhenium_5d = ConfinedOrbital(principal_quantum_number=5,angular_momentum = 2,radial_cutoff_radius = 3.73125*Angstrom,confinement_start_radius = 2.985*Angstrom,additional_charge = 0,confinement_strength = 12.5*Hartree,confinement_power = 2,radial_step_size = 0.001*Bohr)

rhenium_5p = ConfinedOrbital(principal_quantum_number=5,angular_momentum = 1,radial_cutoff_radius = 2.55078125*Angstrom,confinement_start_radius = 2.040625*Angstrom,additional_charge = 0,confinement_strength = 12.5*Hartree,confinement_power = 2,radial_step_size = 0.001*Bohr)

rhenium_5s = ConfinedOrbital(principal_quantum_number=5,angular_momentum = 0,radial_cutoff_radius = 2.07421875*Angstrom,confinement_start_radius = 1.659375*Angstrom,additional_charge = 0,confinement_strength = 12.5*Hartree,confinement_power = 2,radial_step_size = 0.001*Bohr)

rhenium_6s = ConfinedOrbital(principal_quantum_number=6,angular_momentum = 0,radial_cutoff_radius = 2.93671875*Angstrom,confinement_start_radius = 2.349375*Angstrom,additional_charge = 0,confinement_strength = 12.5*Hartree,confinement_power = 2,radial_step_size = 0.001*Bohr)
"""

rhenium_5d = ConfinedOrbital(principal_quantum_number=5,angular_momentum=2,radial_cutoff_radius=5.58550696028*Bohr,confinement_start_radius=4.46840556822*Bohr,additional_charge=0,confinement_strength=17.9034778241*Hartree,confinement_power=1,radial_step_size=0.001*Bohr)

rhenium_6s = ConfinedOrbital(principal_quantum_number=6,angular_momentum=0,radial_cutoff_radius=7.00072343064*Bohr,confinement_start_radius=5.60057874451*Bohr,additional_charge=0,confinement_strength=14.2842380492*Hartree,confinement_power=1,radial_step_size=0.001*Bohr)

rhenium_6s_polarization = PolarizationOrbital(rhenium_6s)
    
RheniumBasis = BasisSet(element=PeriodicTable.Rhenium,orbitals=[rhenium_5d,rhenium_6s,rhenium_6s_polarization],occupations=[5.0,2.0,0.0],hubbard_u=[U,0.0,0.0]*eV,dft_half_parameters=Automatic,filling_method=SphericalSymmetric,onsite_spin_orbit_split=[0.0,0.0,0.0]*eV,pseudopotential=NormConservingPseudoPotential('normconserving/RE.GGAPBE.zip'))
#NOTE: can change pseudopotential here

#RheniumBasis = OpenMXBasisSet(element=PeriodicTable.Rhenium,filename='openmx/pao/Re7.0.pao.zip',atomic_species='s3p2d1',hubbard_u=[0.0,0.0,0.0,0.0,0.0,U]*eV,dft_half_parameters=Automatic,filling_method=SphericalSymmetric,onsite_spin_orbit_split=[0.0,0.0,0.0,0.0,0.0,0.0]*eV,pseudopotential=NormConservingPseudoPotential('normconserving/upf2/Re_PBE13.upf.zip'))

#NOTE: current data uses sg15

#RheniumBasis = BasisSet(element=PeriodicTable.Rhenium,orbitals=[rhenium_5s,rhenium_5p,rhenium_6s,rhenium_5d,rhenium_4f,rhenium_3d,rhenium_4f_0],occupations=[2.0,6.0,2.0,5.0,0.0,0.0,0.0],hubbard_u=[0.0,0.0,0.0,U,0.0,0.0,0.0]*eV,dft_half_parameters=Automatic,filling_method=SphericalSymmetric,onsite_spin_orbit_split=[0.0,0.0,0.0,0.0,0.0,0.0,0.0]*eV,pseudopotential=NormConservingPseudoPotential("normconserving/sg15/gga/75_Re.upf",local_potential_cutoff_threshold=1e-06*Hartree,local_potential_cutoff_radius=6.0*Bohr))

#RheniumBasis = BasisSet(element=PeriodicTable.Rhenium,orbitals=[rhenium_5s,rhenium_5p,rhenium_6s,rhenium_5d,rhenium_4f,rhenium_3d,rhenium_4f_0],occupations=[2.0,6.0,2.0,5.0,0.0,0.0,0.0],hubbard_u=[0.0,0.0,0.0,U,0.0,0.0,0.0]*eV,dft_half_parameters=Automatic,filling_method=SphericalSymmetric,onsite_spin_orbit_split=[0.0,0.0,0.0,0.0,0.0,0.0,0.0]*eV,pseudopotential=NormConservingPseudoPotential("normconserving/pseudodojo/gga/standard/75_Re.upf",local_potential_cutoff_threshold=1e-06*Hartree,local_potential_cutoff_radius=6.0*Bohr))

basis_set = [GGABasis.Sulfur_SingleZetaPolarized,RheniumBasis]
#basis_set = [BasisGGAPBEOMX.Sulfur_7_Tier_0,RheniumBasis]
#basis_set = [BasisGGASG15.Sulfur_Medium,RheniumBasis]

# -------------------------------------------------------------
# Calculator
# -------------------------------------------------------------
#----------------------------------------
# Exchange-Correlation
#----------------------------------------
#exchange_correlation = HybridGGA.HSE06

k_point_sampling = MonkhorstPackGrid(
    na=5,
    nb=5,
    )
numerical_accuracy_parameters = NumericalAccuracyParameters(
    density_mesh_cutoff=45.0*Hartree,
    k_point_sampling=k_point_sampling,
    )

iteration_control_parameters = IterationControlParameters(
    tolerance=5e-05,
    max_steps=200,
    )

calculator = LCAOCalculator(
    basis_set=basis_set,
    exchange_correlation=GGAU.PBE,
    numerical_accuracy_parameters=numerical_accuracy_parameters,
    iteration_control_parameters=iteration_control_parameters,
    )

bulk_configuration.setCalculator(calculator)
nlprint(bulk_configuration)
bulk_configuration.update()
nlsave('ReS2_1Lh_DFT+U_' + str(U) + '_FHI.hdf5', bulk_configuration)
#nlsave('ReS2_1Lh_DFT+U_' + str(U) + '.hdf5', bulk_configuration)

# -------------------------------------------------------------
# Optimize Geometry
# -------------------------------------------------------------

constraints = [BravaisLatticeConstraint(),FixAtomConstraints(atom_selection=[0],fix_cartesian_direction=[True,True,True])]

bulk_configuration = OptimizeGeometry(
    bulk_configuration,
    max_forces=0.05*eV/Ang,
    max_stress=0.1*GPa,
    max_steps=200,
    max_step_length=0.2*Ang,
    constraints=constraints,
    trajectory_filename='ReS2_1Lh_DFT+U_' + str(U) + '_FHI.hdf5',
    trajectory_interval=5,
    restart_strategy=RestartFromTrajectory(),
    optimizer_method=LBFGS(),
    enable_optimization_stop_file=True,
)
nlsave('ReS2_1Lh_DFT+U_' + str(U) + '_FHI.hdf5', bulk_configuration)
#nlsave('ReS2_1Lh_DFT+U_' + str(U) + '.hdf5', bulk_configuration)
nlprint(bulk_configuration)

# -------------------------------------------------------------
# Bandstructure
# -------------------------------------------------------------
bandstructure = Bandstructure(
    configuration=bulk_configuration,
    route=['G', 'K', 'M', 'G'],
    points_per_segment=50,
    bands_above_fermi_level=All,
    method=Full,
    )
nlsave('ReS2_1Lh_DFT+U_' + str(U) + '_FHI.hdf5', bandstructure)
#nlsave('ReS2_1Lh_DFT+U_' + str(U) + '.hdf5', bandstructure)
print(bandstructure.directBandGap())
