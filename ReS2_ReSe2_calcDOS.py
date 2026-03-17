import numpy as np

def main(filename,outFilename,E_max,E_min,dE,N):
    bulkConfig = nlread(filename)[-2]
    elements = np.array(bulkConfig.elements())
    fc = np.array(bulkConfig.fractionalCoordinates())
    #print(ProjectionList(atoms=[0,1,2,3,4,5,6,7,8,9,10,11],elements=[Rhenium,Sulfur,Selenium]))
    #print(ProjectionGenerator(l_quantum_numbers=True,atoms=ElementsProjection))
    #print(Projection(atoms=[0,1,2,3]))
    #projDOS = ProjectedDensityOfStates(bulkConfig,energies = np.concatenate((np.arange(-1.5,-.5,.0025),np.arange(.5,1.5,.0025)))*eV,projections=ProjectionGenerator(l_quantum_numbers=True,atoms=ElementsProjection))
    projection_list = []
    maskList = [np.where((elements == Rhenium)&(fc[:,2]<.5)),np.where((elements != Rhenium)&(fc[:,2]<.5)),np.where((elements == Rhenium)&(fc[:,2]>.5)),np.where((elements != Rhenium)&(fc[:,2]>.5))]
    for i in range(0,len(maskList)):
        if len(maskList[i][0]) > 0:
            print(len(maskList[i][0]),list(maskList[i][0]))
            projection_list.append(Projection(atoms=list(maskList[i][0]),l_quantum_numbers=[0,1,2,3]))
    projDOS = ProjectedDensityOfStates(bulkConfig,energies = np.concatenate((np.arange(-E_max,-E_min,.0025),np.arange(E_min,E_max,.0025)))*eV,projections=projection_list)
    #projDOS = ProjectedDensityOfStates(bulkConfig,energies = np.concatenate((np.arange(-1.5,-.5,.0025),np.arange(.5,1.5,.0025)))*eV,projections=projection_list)

    #projDOS = ProjectedDensityOfStates(bulkConfig,energies = np.concatenate((np.arange(-1.5,-.5,.0025),np.arange(.5,1.5,.0025)))*eV,projections=[Projection(atoms=[0,1,2,3],l_quantum_numbers=[0,1,2,3]),Projection(atoms=[4,5,6,7,8,9,10,11],l_quantum_numbers=[0,1,2,3])])
    #projDOS = ProjectedDensityOfStates(bulkConfig,energies = np.concatenate((np.arange(-1,-.4,.005),np.arange(.4,1,.005)))*eV,kpoints=MonkhorstPackGrid(na=N,nb=N),projections=ProjectionGenerator(l_quantum_numbers=True,atoms=ElementsProjection))
    nlsave(outFilename,projDOS)

main("ReS2_1Lh_DFT+U_2_1_noOpt.hdf5","ReS2_1Lh_DFT+U_2_1_DOS.hdf5",1.5,.5,.0025,5)
main("ReSe2_1Lh_DFT+U_2_1.hdf5","ReSe2_1Lh_DFT+U_2_1_DOS.hdf5",1.5,.5,.0025,5)
#main("ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5","ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_DOS.hdf5",.8,.4,.001,3)
