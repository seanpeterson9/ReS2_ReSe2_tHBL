from matplotlib import pyplot as plt
import numpy as np

def plotDensity(bulkConfigFile,blochStatesFile,N,whichOne):
    bulkConfig = nlread(bulkConfigFile)[-2]
    fc = np.array(bulkConfig.fractionalCoordinates())
    elements = np.array(bulkConfig.elements())
    
    blochGammaVal = nlread(blochStatesFile)[0]
    blochGammaCond = nlread(blochStatesFile)[1]
    blochKVal = nlread(blochStatesFile)[2]
    blochKCond = nlread(blochStatesFile)[3]
    blochGammaPrimeVal = nlread(blochStatesFile)[4]
    blochGammaPrimeCond = nlread(blochStatesFile)[5]
    
    primVecs = bulkConfig.primitiveVectors()
    a = primVecs[0]/Angstrom
    b = primVecs[1]/Angstrom
    c = primVecs[2]/Angstrom
    
    X = np.zeros((N,N))
    Y = np.zeros((N,N))
    psi = np.zeros((N,N)) + 0j
    if whichOne == 'valenceGamma':
        mask = (elements == Sulfur) & (fc[:,2] > .4)
        Re_mask = (elements == Rhenium) & (fc[:,2] < .5)
        x = fc[:,0][mask] * a[0] + fc[:,1][mask] * b[0]
        y = fc[:,0][mask] * a[1] + fc[:,1][mask] * b[1]
        x_Re = fc[:,0][Re_mask] * a[0] + fc[:,1][Re_mask] * b[0]
        y_Re = fc[:,0][Re_mask] * a[1] + fc[:,1][Re_mask] * b[1]
        z = c[2] * .5#np.sum(fc[mask][:,2])/len(fc[mask][:,2])
        for i in range(0,N):
            for j in range(0,N):
                X[i][j] = (i/(N-1))*a[0] + (j/(N-1))*b[0]
                Y[i][j] = (i/(N-1))*a[1] + (j/(N-1))*b[1]
                psi[i][j] = blochGammaVal.evaluate(X[i][j]*Ang,Y[i][j]*Ang,z*Ang).inUnitsOf(Ang**-1.5)
        sort = np.argsort((psi*psi.conj()).real)
        plt.scatter(X,Y,c = (psi*psi.conj()).real)
        #plt.scatter(x,y,c = 'red')
        #plt.scatter(x_Re,y_Re,c = 'orange')
        #plt.show()
    
    if whichOne == 'conductionGamma':
        print(fc[:,2][elements == Selenium])
        mask = (elements == Selenium) & (fc[:,2] < .6)
        Re_mask = (elements == Rhenium) & (fc[:,2] > .5)
        x = fc[:,0][mask] * a[0] + fc[:,1][mask] * b[0]
        y = fc[:,0][mask] * a[1] + fc[:,1][mask] * b[1]
        x_Re = fc[:,0][Re_mask] * a[0] + fc[:,1][Re_mask] * b[0]
        y_Re = fc[:,0][Re_mask] * a[1] + fc[:,1][Re_mask] * b[1]
        z = c[2] * .5#np.sum(fc[mask][:,2])/len(fc[mask][:,2])
        for i in range(0,N):
            for j in range(0,N):
                X[i][j] = (i/(N-1))*a[0] + (j/(N-1))*b[0]
                Y[i][j] = (i/(N-1))*a[1] + (j/(N-1))*b[1]
                psi[i][j] = blochGammaCond.evaluate(X[i][j]*Ang,Y[i][j]*Ang,z*Ang).inUnitsOf(Ang**-1.5)
        sort = np.argsort((psi*psi.conj()).real)
        plt.scatter(X,Y,c = (psi*psi.conj()).real)
        #plt.scatter(x,y,c = 'red')
        #plt.scatter(x_Re,y_Re,c = 'orange')
        #plt.show()
    if whichOne == 'valenceK':
        mask = (elements == Sulfur) & (fc[:,2] > .4)
        Re_mask = (elements == Rhenium) & (fc[:,2] < .5)
        x = fc[:,0][mask] * a[0] + fc[:,1][mask] * b[0]
        y = fc[:,0][mask] * a[1] + fc[:,1][mask] * b[1]
        x_Re = fc[:,0][Re_mask] * a[0] + fc[:,1][Re_mask] * b[0]
        y_Re = fc[:,0][Re_mask] * a[1] + fc[:,1][Re_mask] * b[1]
        z = c[2] * .5#np.sum(fc[mask][:,2])/len(fc[mask][:,2])
        for i in range(0,N):
            for j in range(0,N):
                X[i][j] = (i/(N-1))*a[0] + (j/(N-1))*b[0]
                Y[i][j] = (i/(N-1))*a[1] + (j/(N-1))*b[1]
                psi[i][j] = blochKVal.evaluate(X[i][j]*Ang,Y[i][j]*Ang,z*Ang).inUnitsOf(Ang**-1.5)
        sort = np.argsort((psi*psi.conj()).real)
        plt.scatter(X,Y,c = (psi*psi.conj()).real)
        #plt.scatter(x,y,c = 'red')
        #plt.scatter(x_Re,y_Re,c = 'orange')
        #plt.show()
    
    if whichOne == 'conductionK':
        print(fc[:,2][elements == Selenium])
        mask = (elements == Selenium) & (fc[:,2] < .6)
        Re_mask = (elements == Rhenium) & (fc[:,2] > .5)
        x = fc[:,0][mask] * a[0] + fc[:,1][mask] * b[0]
        y = fc[:,0][mask] * a[1] + fc[:,1][mask] * b[1]
        x_Re = fc[:,0][Re_mask] * a[0] + fc[:,1][Re_mask] * b[0]
        y_Re = fc[:,0][Re_mask] * a[1] + fc[:,1][Re_mask] * b[1]
        z = c[2] * .5#np.sum(fc[mask][:,2])/len(fc[mask][:,2])
        for i in range(0,N):
            for j in range(0,N):
                X[i][j] = (i/(N-1))*a[0] + (j/(N-1))*b[0]
                Y[i][j] = (i/(N-1))*a[1] + (j/(N-1))*b[1]
                psi[i][j] = blochKCond.evaluate(X[i][j]*Ang,Y[i][j]*Ang,z*Ang).inUnitsOf(Ang**-1.5)
        sort = np.argsort((psi*psi.conj()).real)
        plt.scatter(X,Y,c = (psi*psi.conj()).real)
        #plt.scatter(x,y,c = 'red')
        #plt.scatter(x_Re,y_Re,c = 'orange')
        #plt.show()
    if whichOne == 'valenceGammaPrime':
        mask = (elements == Sulfur) & (fc[:,2] > .4)
        Re_mask = (elements == Rhenium) & (fc[:,2] < .5)
        x = fc[:,0][mask] * a[0] + fc[:,1][mask] * b[0]
        y = fc[:,0][mask] * a[1] + fc[:,1][mask] * b[1]
        x_Re = fc[:,0][Re_mask] * a[0] + fc[:,1][Re_mask] * b[0]
        y_Re = fc[:,0][Re_mask] * a[1] + fc[:,1][Re_mask] * b[1]
        z = c[2] * .5#np.sum(fc[mask][:,2])/len(fc[mask][:,2])
        for i in range(0,N):
            for j in range(0,N):
                X[i][j] = (i/(N-1))*a[0] + (j/(N-1))*b[0]
                Y[i][j] = (i/(N-1))*a[1] + (j/(N-1))*b[1]
                psi[i][j] = blochGammaPrimeVal.evaluate(X[i][j]*Ang,Y[i][j]*Ang,z*Ang).inUnitsOf(Ang**-1.5)
        sort = np.argsort((psi*psi.conj()).real)
        plt.scatter(X,Y,c = (psi*psi.conj()).real)
        #plt.scatter(x,y,c = 'red')
        #plt.scatter(x_Re,y_Re,c = 'orange')
        #plt.show()
    
    if whichOne == 'conductionGammaPrime':
        print(fc[:,2][elements == Selenium])
        mask = (elements == Selenium) & (fc[:,2] < .6)
        Re_mask = (elements == Rhenium) & (fc[:,2] > .5)
        x = fc[:,0][mask] * a[0] + fc[:,1][mask] * b[0]
        y = fc[:,0][mask] * a[1] + fc[:,1][mask] * b[1]
        x_Re = fc[:,0][Re_mask] * a[0] + fc[:,1][Re_mask] * b[0]
        y_Re = fc[:,0][Re_mask] * a[1] + fc[:,1][Re_mask] * b[1]
        z = c[2] * .5#np.sum(fc[mask][:,2])/len(fc[mask][:,2])
        for i in range(0,N):
            for j in range(0,N):
                X[i][j] = (i/(N-1))*a[0] + (j/(N-1))*b[0]
                Y[i][j] = (i/(N-1))*a[1] + (j/(N-1))*b[1]
                psi[i][j] = blochGammaPrimeCond.evaluate(X[i][j]*Ang,Y[i][j]*Ang,z*Ang).inUnitsOf(Ang**-1.5)
        sort = np.argsort((psi*psi.conj()).real)
        plt.scatter(X,Y,c = (psi*psi.conj()).real)
        #plt.scatter(x,y,c = 'red')
        #plt.scatter(x_Re,y_Re,c = 'orange')
        #plt.show()

"""
plt.subplot(3,2,1)
plotDensity('ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_blochState.hdf5',100,'valenceGamma')
plt.subplot(3,2,2)
plotDensity('ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_blochState.hdf5',100,'conductionGamma')
plt.subplot(3,2,3)
plotDensity('ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_blochState.hdf5',100,'valenceK')
plt.subplot(3,2,4)
plotDensity('ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_blochState.hdf5',100,'conductionK')
plt.subplot(3,2,5)
plotDensity('ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_blochState.hdf5',100,'valenceGammaPrime')
plt.subplot(3,2,6)
plotDensity('ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_blochState.hdf5',100,'conductionGammaPrime')
plt.show()
"""

def main(bulkConfigFile,blochStatesFile,N,deltaEGamma):
    bulkConfig = nlread(bulkConfigFile)[-2]
    
    blochGammaVal = nlread(blochStatesFile)[0]
    blochGammaCond = nlread(blochStatesFile)[1]
    
    primVecs = bulkConfig.primitiveVectors()
    a = primVecs[0]/Angstrom
    b = primVecs[1]/Angstrom
    c = primVecs[2]/Angstrom
    
    dk_a = np.sqrt(a[0]**2+a[1]**2)/(N-1)
    dk_b = np.sqrt(b[0]**2+b[1]**2)/(N-1)
    dk_c = c[2]/(N-1)
    
    d3k = dk_a*dk_b*dk_c*np.sin(2*np.pi/3)
    
    X = np.zeros((N,N,N))
    Y = np.zeros((N,N,N))
    Z = np.zeros((N,N,N))
    
    psiGammaVal = np.ones((N,N,N)) + 0j
    psiDerivGammaVal_x = np.ones((N,N,N)) + 0j
    psiDerivGammaVal_y = np.ones((N,N,N)) + 0j
    psiDerivGammaVal_z = np.ones((N,N,N)) + 0j
    psi2GammaVal = np.ones((N,N,N)) + 0j
    psiGammaCond = np.ones((N,N,N)) + 0j
    psiDerivGammaCond_x = np.ones((N,N,N)) + 0j
    psiDerivGammaCond_y = np.ones((N,N,N)) + 0j
    psiDerivGammaCond_z = np.ones((N,N,N)) + 0j
    psi2GammaCond = np.ones((N,N,N)) + 0j
    
    for i in range(0,N):
        for j in range(0,N):
            for k in range(0,N):
                X[i][j][k] = (i/(N-1))*a[0] + (j/(N-1))*b[0]
                Y[i][j][k] = (i/(N-1))*a[1] + (j/(N-1))*b[1]
                Z[i][j][k] = (i/(N-1))*c[2]
                
                if Z[i][j][k] > 5 or Z[i][j][k] < 25:
                    
                    psiGammaVal[i][j][k] = blochGammaVal.evaluate(X[i][j][k]*Ang,Y[i][j][k]*Ang,Z[i][j][k]*Ang).inUnitsOf(Ang**-1.5)
                    tmp = blochGammaVal.derivatives(X[i][j][k]*Ang,Y[i][j][k]*Ang,Z[i][j][k]*Ang).inUnitsOf(Ang**-2.5)
                    psiDerivGammaVal_x[i][j][k] = tmp[0]
                    psiDerivGammaVal_y[i][j][k] = tmp[1]
                    psiDerivGammaVal_z[i][j][k] = tmp[2]
                    psi2GammaVal[i][j][k] = psiGammaVal[i][j][k] * psiGammaVal[i][j][k].conj()
                    
                    psiGammaCond[i][j][k] = blochGammaCond.evaluate(X[i][j][k]*Ang,Y[i][j][k]*Ang,Z[i][j][k]*Ang).inUnitsOf(Ang**-1.5)
                    tmp = blochGammaCond.derivatives(X[i][j][k]*Ang,Y[i][j][k]*Ang,Z[i][j][k]*Ang).inUnitsOf(Ang**-2.5)
                    psiDerivGammaCond_x[i][j][k] = tmp[0]
                    psiDerivGammaCond_y[i][j][k] = tmp[1]
                    psiDerivGammaCond_z[i][j][k] = tmp[2]
                    psi2GammaCond[i][j][k] = psiGammaCond[i][j][k] * psiGammaCond[i][j][k].conj()
    
    norm_GammaVal = np.sqrt(d3k*np.sum(psi2GammaVal.real))
    norm_GammaCond = np.sqrt(d3k*np.sum(psi2GammaCond.real))
    
    psiGammaVal = psiGammaVal / norm_GammaVal
    psiDerivGammaVal_x = psiDerivGammaVal_x / norm_GammaVal
    psiDerivGammaVal_y = psiDerivGammaVal_y / norm_GammaVal
    psiDerivGammaVal_z = psiDerivGammaVal_z / norm_GammaVal
    psiGammaCond = psiGammaCond / norm_GammaCond
    psiDerivGammaCond_x = psiDerivGammaCond_x / norm_GammaCond
    psiDerivGammaCond_y = psiDerivGammaCond_y / norm_GammaCond
    psiDerivGammaCond_z = psiDerivGammaCond_z / norm_GammaCond
    
    T_Gamma = np.array([d3k*np.sum(((psiDerivGammaVal_x*psiGammaCond.conj())*(psiDerivGammaVal_x*psiGammaCond.conj()).conj()).real),d3k*np.sum(((psiDerivGammaVal_y*psiGammaCond.conj())*(psiDerivGammaVal_y*psiGammaCond.conj()).conj()).real),d3k*np.sum(((psiDerivGammaVal_z*psiGammaCond.conj())*(psiDerivGammaVal_z*psiGammaCond.conj()).conj()).real)])
    T_Gamma2 = np.array([d3k*np.sum(((psiDerivGammaCond_x*psiGammaVal.conj())*(psiDerivGammaCond_x*psiGammaVal.conj()).conj()).real),d3k*np.sum(((psiDerivGammaCond_y*psiGammaVal.conj())*(psiDerivGammaCond_y*psiGammaVal.conj()).conj()).real),d3k*np.sum(((psiDerivGammaCond_z*psiGammaVal.conj())*(psiDerivGammaCond_z*psiGammaVal.conj()).conj()).real)])
    
    phi = np.linspace(0,2*np.pi,201)
    A_dot_M = np.zeros(phi.shape)
    A_dot_M2 = np.zeros(phi.shape)
    #"""
    for i in range(0,len(phi)):
        A_dot_M[i] = np.abs(T_Gamma[0]*(np.cos(phi[i])**2) + T_Gamma[1]*(np.sin(phi[i])**2))
        A_dot_M2[i] = np.abs(T_Gamma2[0]*(np.cos(phi[i])**2) + T_Gamma2[1]*(np.sin(phi[i])**2))
    #plt.subplot(projection='polar')
    #plt.plot(phi,A_dot_M,c = 'orange')
    #plt.plot(phi,A_dot_M2,c = 'red')
    #plt.show()
    print(max(A_dot_M))
    print(max(A_dot_M2))
    #print(T_Gamma)
    #print(np.sqrt(np.sum(T_Gamma*T_Gamma)))
    #print(T_Gamma2)
    #print(np.sqrt(np.sum(T_Gamma2*T_Gamma2)))
    #"""
    T_Gamma = deltaEGamma*deltaEGamma*np.array([d3k*np.sum(((psiGammaVal*X*psiGammaCond.conj())*(psiGammaVal*X*psiGammaCond.conj()).conj()).real),d3k*np.sum(((psiGammaVal*Y*psiGammaCond.conj())*(psiGammaVal*Y*psiGammaCond.conj()).conj()).real),d3k*np.sum(((psiGammaVal*Z*psiGammaCond.conj())*(psiGammaVal*Z*psiGammaCond.conj()).conj()).real)])
    
    #print(T_Gamma)
    #print(np.sqrt(np.sum(T_Gamma*T_Gamma)))
    #plt.subplot(projection='polar')
    for i in range(0,len(phi)):
        A_dot_M[i] = np.abs(T_Gamma[0]*(np.cos(phi[i])**2) + T_Gamma[1]*(np.sin(phi[i])**2))
    plt.plot(phi,A_dot_M,c = 'black')
    plt.ylim([0,.02])
    print(max(A_dot_M))
    #plt.show()

plt.figure(figsize=(9,6))
#plt.subplot(projection='polar')
plt.subplot(2,4,1,projection='polar')
plt.title(r'$\theta = 7.89^\circ$')
print(7.89)
main('ReS2_ReSe2_7.89t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_7.89t_AA_latticeMismatch_DFT+U_2_blochState.hdf5',75,.851)
print(' ')
plt.subplot(2,4,2,projection='polar')
plt.title(r'$\theta = 8.517^\circ$')
print(8.517)
main('ReS2_ReSe2_8.517t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_8.517t_AA_latticeMismatch_DFT+U_2_blochState.hdf5',75,.934)
print(' ')
plt.subplot(2,4,3,projection='polar')
plt.title(r'$\theta = 10.158^\circ$')
print(10.158)
main('ReS2_ReSe2_10.158t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_10.158t_AA_latticeMismatch_DFT+U_2_blochState(1).hdf5',75,.944)
print(' ')
plt.subplot(2,4,4,projection='polar')
plt.title(r'$\theta = 12.52^\circ$')
print(12.52)
main('ReS2_ReSe2_12.52t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_12.52t_AA_latticeMismatch_DFT+U_2_blochState(1).hdf5',75,.942)
print(' ')
plt.subplot(2,4,5,projection='polar')
plt.title(r'$\theta = 16.1^\circ$')
print(16.1)
main('ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_blochState.hdf5',75,.898)
print(' ')
plt.subplot(2,4,6,projection='polar')
plt.title(r'$\theta = 19.11^\circ$')
print(19.11)
main('ReS2_ReSe2_19.11t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_19.11t_AA_latticeMismatch_DFT+U_2_blochState.hdf5',75,.924)
print(' ')
plt.subplot(2,4,7,projection='polar')
plt.title(r'$\theta = 25.68^\circ$')
print(25.69)
main('ReS2_ReSe2_25.69t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_25.69t_AA_latticeMismatch_DFT+U_2_blochState.hdf5',75,.943)
print(' ')
plt.subplot(2,4,8,projection='polar')
plt.title(r'$\theta = 31.95^\circ$')
print(31.95)
main('ReS2_ReSe2_31.95t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_31.95t_AA_latticeMismatch_DFT+U_2_blochState.hdf5',75,.947)
plt.show()
#main('ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_16.1t_AA_latticeMismatch_DFT+U_2_blochState.hdf5',150,.898)
