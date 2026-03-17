from matplotlib import pyplot as plt
from matplotlib import gridspec as gs
import numpy as np

def plotBandStruct(bandFilenameList,dosFilenameList,ymin1,ymax1,yticks1,ylabels1,ymin2,ymax2,yticks2,ylabels2,titleList):
    fig = plt.figure(figsize=(9,6))
    outer = gs.GridSpec(2,3,wspace=0.3,hspace=0.3)
    
    for i in range(6):
        bandFilename = bandFilenameList[i]
        dosFilename = dosFilenameList[i]
        
        bandStruct = nlread(bandFilename)[-1]
        bulkConfig = nlread(bandFilename)[-2]

        elements = np.array(bulkConfig.elements())
        fc = np.array(bulkConfig.fractionalCoordinates())
        
        projDOS = nlread(dosFilename)[0]
        projDOSenergy = projDOS.energies().inUnitsOf(eV)
        projDOSEval = projDOS.evaluate(normalization=NormalizeByNumberOfAtoms()).inUnitsOf(eV**-1)
        projections = projDOS.projections()
        
        Re_DOS = np.zeros(projDOSenergy.shape)
        Re_DOS_bottom = np.zeros(projDOSenergy.shape)
        Re_DOS_top = np.zeros(projDOSenergy.shape)
        S_DOS = np.zeros(projDOSenergy.shape)
        Se_DOS = np.zeros(projDOSenergy.shape)
        
        #labels = [r'Re (ReS$_2$ layer)',r'Re (ReSe$_2$ layer)',r'S',r'Se']
        labels = [r'Re',r'Re',r'S',r'Se']
        colors = ['red','orange','blue','green']
        bands = np.array(bandStruct.evaluate().inUnitsOf(eV))
        N = np.linspace(0,len(bands[:,0]),len(bands[:,0]))
        inner = gs.GridSpecFromSubplotSpec(2,2,subplot_spec=outer[i],wspace=0.1,hspace=0.1)
        below = np.where(bands[0] < 0)
        above = np.where(bands[0] > 0)

        print(bandFilename,bandStruct.directBandGap(),bandStruct.energyZero().inUnitsOf(eV),bands[0][below[0][-1]],bands[0][above[0][0]])
        for j in range(4):
            ax = plt.Subplot(fig,inner[j])
            ax.tick_params(direction = 'in')
            if j % 2 == 0:
                for k in range(0,len(bands[0])):
                    ax.plot(N,bands[:,k],c = 'black')
                ax.set_xlim(0,150)
                ax.set_xticks([0,50,100,150])
                if j == 2:
                    if i > 2:
                        ax.set_xticklabels([r'$\Gamma$',r'$K$',r'$M$',r'$\Gamma$'],fontsize = 10)
                    else:
                        ax.set_xticklabels([])
                    ax.set_ylim(ymin2[i],ymax2[i]+.2*np.abs(ymax2[i]-ymin2[i]))
                    ax.set_yticks(yticks2[i])
                    ax.set_yticklabels(ylabels2[i])
                    """
                    if i % 2 == 1:
                        ax.set_yticklabels([])
                    if i < 2:
                        ax.set_yticks([-.8,-.7,-.6])
                    else:
                        ax.set_yticks([-.7,-.65,-.6])
                    """
                    
                    ax.spines['top'].set_visible(False)
                    ax.xaxis.tick_bottom()
                    ax.plot([50,50],[ymin2[i],ymax2[i]+.2*np.abs(ymax2[i]-ymin2[i])],ls = ':',c = 'black')
                    ax.plot([100,100],[ymin2[i],ymax2[i]+.2*np.abs(ymax2[i]-ymin2[i])],ls = ':',c = 'black')
                    kwargs = dict(transform=ax.transAxes, color='k', clip_on=False)
                    d = .01
                    ax.plot((-d,d),(1-d,1+d),**kwargs)
                    ax.plot((1-d,1+d),(1-d,1+d),**kwargs)
                    fig.add_subplot(ax)
                else:
                    ax.set_xticklabels([])
                    ax.set_ylim(ymin1[i]-.2*np.abs(ymax1[i]-ymin1[i]),ymax1[i])
                    """
                    if i < 2:
                        ax.set_yticks([.6,.7,.8])
                    else:
                        ax.set_yticks([.6,.65,.7])
                    """
                    ax.set_yticks(yticks1[i])
                    ax.set_yticklabels(ylabels1[i])
                    ax.spines['bottom'].set_visible(False)
                    ax.xaxis.tick_top()
                    ax.plot([50,50],[ymin1[i]-.2*np.abs(ymax1[i]-ymin1[i]),ymax1[i]],ls = ':',c = 'black')
                    ax.plot([100,100],[ymin1[i]-.2*np.abs(ymax1[i]-ymin1[i]),ymax1[i]],ls = ':',c = 'black')
                    """
                    if i % 3 == 0:
                        ax.text(-90,ymin1[i]-.07*(np.abs(ymax1[i]-ymin1[i])/.1),r'$E - \epsilon_F$ (eV)',fontsize = 12,rotation = 'vertical')
                    
                    print(i,ymin1[i]-ymax1[i])
                    if i < 2:
                        ax.text(49,ymax1[i]+.015*(np.abs(ymin1[i]-ymax1[i])/.1),titleList[i],fontsize = 12)
                    else:
                        ax.text(3,ymax1[i]+.015*(np.abs(ymin1[i]-ymax1[i])/.1),titleList[i],fontsize = 12)
                    """
                    kwargs = dict(transform=ax.transAxes, color='k', clip_on=False)
                    d = .01
                    ax.plot((-d,d),(-d,d),**kwargs)
                    ax.plot((1-d,1+d),(-d,d),**kwargs)
                    fig.add_subplot(ax)
            else:
                DOSEval = np.zeros(projDOSEval[0].shape)
                for k in range(0,len(projections)):
                    for l in range(0,len(projDOSenergy)):
                        if i < 2:
                            if elements[projections[k].atoms()[0]] == Rhenium:
                                Re_DOS[l] = Re_DOS[l] + projDOSEval[k][l]
                            if elements[projections[k].atoms()[0]] == Selenium:
                                Se_DOS[l] = Se_DOS[l] + projDOSEval[k][l]
                            if elements[projections[k].atoms()[0]] == Sulfur:
                                S_DOS[l] = S_DOS[l] + projDOSEval[k][l]

                        else:
                            if elements[projections[k].atoms()[0]] == Rhenium and fc[projections[k].atoms()[0]][2] < .5:
                                Re_DOS_bottom[l] = Re_DOS_bottom[l] + projDOSEval[k][l]
                            if elements[projections[k].atoms()[0]] == Rhenium and fc[projections[k].atoms()[0]][2] > .5:
                                Re_DOS_top[l] = Re_DOS_top[l] + projDOSEval[k][l]
                            if elements[projections[k].atoms()[0]] == Selenium:
                                Se_DOS[l] = Se_DOS[l] + projDOSEval[k][l]
                            if elements[projections[k].atoms()[0]] == Sulfur:
                                S_DOS[l] = S_DOS[l] + projDOSEval[k][l]
                    
                    #DOSEval = DOSEval + projDOSEval[k]
                    #if k == 1 or k == 2 or k == 6:
                    #	ax.plot(projDOSEval[k],projDOSenergy,c = colors[k],label = labels[k])
                if j == 3:
                    """
                    if i == 0:
                        ax.text(.77*3,-.8 + .07*(-.3 + .8),'(a)',fontsize=12)
                    if i == 1:
                        ax.text(.77*3,-.8 + (Ef_ReS2 - Ef_ReSe2) + .07*(-.3 + .8),'(b)',fontsize=12)
                    if i == 2:
                        ax.text(.77*.5,-.5 + .07*(-.4 + .5),'(c)',fontsize=12)
                    if i == 3:
                        ax.text(.77*.5,-.5 + .07*(-.4 + .5),'(d)',fontsize=12)
                    if i == 4:
                        ax.text(.77*.5,-.47 + .07*(-.42 + .47),'(e)',fontsize=12)
                    if i == 5:
                        ax.text(.77*.5,-.43 + .07*(-.38 + .44),'(f)',fontsize=12)
                    """
                    if i == 0:
                        ax.plot(Re_DOS,projDOSenergy,c = colors[0],label=labels[0])
                        ax.plot(S_DOS,projDOSenergy,c = colors[2],label=labels[2])
                    elif i == 1:
                        ax.plot(Re_DOS,projDOSenergy,c = colors[1],label=labels[1])
                        ax.plot(Se_DOS,projDOSenergy,c = colors[3],label=labels[3])
                    else:
                        #ax.plot(Re_DOS_bottom,projDOSenergy,c = colors[0])
                        ax.plot(Re_DOS_top,projDOSenergy,c = colors[1],label=labels[1])
                        #ax.plot(S_DOS,projDOSenergy,c = colors[2])
                        ax.plot(Se_DOS,projDOSenergy,c = colors[3],label=labels[3])
                    if i == 5:
                        ax.legend(frameon=False,loc='upper right',fontsize = 10)
                    """
                    if i > 2:
                        ax.set_xlabel('DOS (states/eV atom)',fontsize = 12)
                    """
                    if i < 2:
                        ax.set_xlim(0,3)
                        ax.set_xticks([0,1.5,3])
                        ax.set_xticklabels([r'$0$',r'$1.5$',r'$3.0$'])
                    
                    else:
                        #ax.set_xlim(0,.01)
                        ax.set_xlim(0,.5)
                        ax.set_xticks([0,.25,.5])
                        ax.set_xticklabels([r'0',r'.25',r'.5'])
                    
                    #ax.set_ylim(-energyList[i],-.58)
                    ax.set_ylim(ymin2[i],ymax2[i]+.2*np.abs(ymax2[i]-ymin2[i]))
                    ax.set_yticks(yticks2[i])
                    ax.set_yticklabels([])
                    ax.spines['top'].set_visible(False)
                    ax.xaxis.tick_bottom()
                    kwargs = dict(transform=ax.transAxes, color='k', clip_on=False)
                    d = .01
                    ax.plot((-d,d),(1-d,1+d),**kwargs)
                    ax.plot((1-d,1+d),(1-d,1+d),**kwargs)
                    fig.add_subplot(ax)
                else:
                    if i == 0:
                        ax.plot(Re_DOS,projDOSenergy,c = colors[0],label=labels[0])
                        ax.plot(S_DOS,projDOSenergy,c = colors[2],label=labels[2])
                    elif i == 1:
                        ax.plot(Re_DOS,projDOSenergy,c = colors[1],label=labels[1])
                        ax.plot(Se_DOS,projDOSenergy,c = colors[3],label=labels[3])
                    else:
                        ax.plot(Re_DOS_bottom,projDOSenergy,c = colors[0],label=labels[0])
                        #ax.plot(Re_DOS_top,projDOSenergy,c = colors[1])
                        ax.plot(S_DOS,projDOSenergy,c = colors[2],label=labels[2])
                        #ax.plot(Se_DOS,projDOSenergy,c = colors[3])
                    if i == 5:
                        ax.legend(frameon=False,loc='lower right',fontsize = 10)
                    if i < 2:
                        ax.set_xlim(0,3)
                        ax.set_xticks([0,1.5,3])
                    
                    else:
                        #ax.set_xlim(0,.01)
                        ax.set_xlim(0,.5)
                        ax.set_xticks([0,.25,.5])
                    
                    ax.set_xticklabels([])
                    ax.set_ylim(ymin1[i]-.2*np.abs(ymax1[i]-ymin1[i]),ymax1[i])
                    ax.set_yticks(yticks1[i])
                    ax.set_yticklabels([])
                    ax.spines['bottom'].set_visible(False)
                    ax.xaxis.tick_top()
                    kwargs = dict(transform=ax.transAxes, color='k', clip_on=False)
                    d = .01
                    ax.plot((-d,d),(-d,d),**kwargs)
                    ax.plot((1-d,1+d),(-d,d),**kwargs)
                    fig.add_subplot(ax)
    plt.savefig('bandStructFig.png',dpi=500)
    plt.subplots_adjust(left = .08,right = .96,top = .95,bottom = .09)
    plt.savefig('bandStructFig.png',dpi=500)
    plt.show()

Ef_ReS2 = -4.970318429653341
Ef_ReSe2 = -4.653258961537207

plotBandStruct(['ReS2_1Lh_DFT+U_2.hdf5','ReSe2_1Lh_DFT+U_2.hdf5','ReS2_ReSe2_12.52t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_10.158t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_8.517t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5','ReS2_ReSe2_7.89t_AA_latticeMismatch_DFT+U_2_bandStruct.hdf5'],['ReS2_1Lh_DFT+U_2_DOS(1).hdf5','ReSe2_1Lh_DFT+U_2_DOS(1).hdf5','ReS2_ReSe2_12.52t_AA_latticeMismatch_DFT+U_2_DOS_FermiZoom.hdf5','ReS2_ReSe2_10.158t_AA_latticeMismatch_DFT+U_2_DOS_FermiZoom.hdf5','ReS2_ReSe2_8.517t_AA_latticeMismatch_DFT+U_2_DOS_FermiZoom.hdf5','ReS2_ReSe2_7.89t_AA_latticeMismatch_DFT+U_2_DOS_FermiZoom.hdf5'],[.6,.6-(Ef_ReSe2-Ef_ReS2),.5,.5,.5,.45],[1.1,1.1-(Ef_ReSe2-Ef_ReS2),.6,.6,.55,.5],[[.6,.7,.8,.9,1,1.1],np.array([.6,.7,.8,.9,1,1.1])-(Ef_ReSe2-Ef_ReS2),[.5,.52,.54,.56,.58,.6],[.5,.52,.54,.56,.58,.6],[.5,.51,.52,.53,.54,.55],[.45,.46,.47,.48,.49,.5]],[[r'$.6$',r'$.7$',r'$.8$',r'$.9$',r'$1.0$',r'$1.1$'],[r'$.6$',r'$.7$',r'$.8$',r'$.9$',r'$1.0$',r'$1.1$'],[r'$.50$',r'$.52$',r'$.54$',r'$.56$',r'$.58$',r'$.60$'],[r'$.50$',r'$.52$',r'$.54$',r'$.56$',r'$.58$',r'$.60$'],[r'$.50$',r'$.51$',r'$.52$',r'$.53$',r'$.54$',r'$.55$'],[r'$.45$',r'$.46$',r'$.47$',r'$.48$',r'$.49$',r'$.50$']],[-.8,-.8-(Ef_ReSe2-Ef_ReS2),-.5,-.5,-.47,-.43],[-.3,-.3-(Ef_ReSe2-Ef_ReS2),-.4,-.4,-.42,-.38],[[-.8,-.7,-.6,-.5,-.4,-.3],np.array([-.8,-.7,-.6,-.5,-.4,-.3])-(Ef_ReSe2-Ef_ReS2),[-.5,-.48,-.46,-.44,-.42,-.4],[-.5,-.48,-.46,-.44,-.42,-.4],[-.47,-.46,-.45,-.44,-.43,-.42],[-.43,-.42,-.41,-.4,-.39,-.38]],[[r'$-.8$',r'$-.7$',r'$-.6$',r'$-.5$',r'$-.4$',r'$-.3$'],[r'$-.8$',r'$-.7$',r'$-.6$',r'$-.5$',r'$-.4$',r'$-.3$'],[r'$-.50$',r'$-.48$',r'$-.46$',r'$-.44$',r'$-.42$',r'$-.40$'],[r'$-.50$',r'$-.48$',r'$-.46$',r'$-.44$',r'$-.42$',r'$-.40$'],[r'$-.47$',r'$-.46$',r'$-.45$',r'$-.44$',r'$-.43$',r'$-.42$'],[r'$-.43$',r'$-.42$',r'$-.41$',r'$-.40$',r'$-.39$',r'$-.38$']],['monolayer 1T\' ReS$_2$','monolayer 1T\' ReSe$_2$',r'tHBL ReS$_2$-ReSe$_2$ $\theta = 12.52^\circ$',r'tHBL ReS$_2$-ReSe$_2$ $\theta = 10.158^\circ$',r'tHBL ReS$_2$-ReSe$_2$ $\theta = 8.517^\circ$',r'tHBL ReS$_2$-ReSe$_2$ $\theta = 7.89^\circ$'])

