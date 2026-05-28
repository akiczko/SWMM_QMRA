#!/usr/bin/env python3
"""
qmraGuiGraphicFrame.py - Visualization and plotting components for QMRA-SWMM GUI.

Provides the qmraGraphicFrame class (embeddable Tkinter Frame) that renders
interactive scientific plots using matplotlib:

- Empirical vs. fitted cumulative distribution functions (CDFs)
- Monte Carlo boxplots of DALYs, P_inf/year, P_illness/year
- Threshold exceedance statistics and quantile visualizations
- Support for linking plots to shapefile geometries

All figures are generated from data stored in a calculationCore instance.
This separation keeps plotting independent from the calculation and main GUI logic.

Developed in cooperation with:
  Department of Science and Engineering of Materials, Environment and Urban Planning – SIMAU,
  Polytechnic University of Marche.

Funding:
  This work was supported by the Horizon Europe WATERUN Project,
  “Innovative methodology to prevent and mitigate diffuse pollution from urban water runoff”,
  which has received funding from the European Union by the Horizon Europe program
  under grant agreement n° 101060922.

Reference: Szeląg et al. (2025) Sci. Total Environ.
"""

import tkinter as tk
from tkinter import ttk
from typing import Any
from typing_extensions import Literal
from matplotlib.backends.backend_tkagg import (FigureCanvasTkAgg, NavigationToolbar2Tk)
import matplotlib.pyplot as plt
from tkinter import filedialog as fd
import pandas as pd
from CalculationBlock import calculationCore

import numpy as np  # for plot calculations


class qmraGraphicFrame(tk.Frame):
    def __init__(self, master, calcBlock:calculationCore) -> None:
        super().__init__(master)
        plt.rcParams.update({'font.size': 8})
        # init additionally accepts calculationCore 
        self.calcBlock = calcBlock
        self.selectedDistribution = "empirical"

        # flag for adding E.Coli threshoolds
        self.drawEColiThresholds = tk.BooleanVar(value=False)

        # 250 UFC/100mL (excellent quality for bathing water);
        # 500 UFC/100mL (good quality for bathing water);
        # 1000 UFC/100mL (Draft of Italian limit for urban reuse)
        self.eColiThresholds = [2500,5000,10000]
        self.eColiThresholdsLabels = ["Excellent quality for bathing water","Good quality for bathing water","Draft of Italian limit for urban reuse"]
        self.eColiThresholdsColors = ["lawngreen","green","darkgreen"]
        self.grid_columnconfigure(0,weight=1)
        self.grid_columnconfigure(1,weight=1)
        self.grid_columnconfigure(2,weight=1)
        prow = 0 
        
        # plots and save data dict:
        self.plotTypes = {'histogram':self.histogram,
                          'Node boxplot': self.nodeBoxPlot,
                          'Raw node boxplot': self.nodeBoxPlotRaw,
                          'ecdf':self.ecdf,
                          'DALYs':lambda : self.qmraBoxPLots(field="DALYs"),
                          "PinfCombined":lambda : self.qmraBoxPLots(field="PinfCombined"),
                          "PIllnessYear":lambda : self.qmraBoxPLots(field="PIllnessYear"),
                          'XY DALYs':lambda : self.qmraXYPLots(field="DALYs"),
                          "XY PinfCombined":lambda : self.qmraXYPLots(field="PinfCombined"),
                          "XY PIllnessYear":lambda : self.qmraXYPLots(field="PIllnessYear")  }

        self.saveDataTypes = {'histogram':self.saveConcentrations,
                              'Node boxplot': self.saveConcentrationsAllNodesLogReduced,
                              'Raw Node boxplot': self.saveConcentrationsAllNodes,
                              'ecdf': self.saveConcentrations,
                              'DALYs':self.saveConcentrations,
                              "PinfCombined":self.saveConcentrations,
                              "PIllnessYear":self.saveConcentrations,
                              'XY DALYs':self.saveConcentrations,
                              "XY PinfCombined":self.saveConcentrations,
                              "XY PIllnessYear":self.saveConcentrations}
        
        self.distributionSupportedPlots = ['ecdf']

        self.addDataType = "none" #|e.g. "Links" - for the addDataComboboxSelection
        self.addDataTextStr = tk.StringVar(value="Node (←→)")
        self.distroBestDescription = tk.StringVar(value="Select a distribution with the highest p-value of the test")
        #################################################################################
        # Figure
        #################################################################################
        self.FigureCanvasFrame = tk.Frame(self) #in a frame, as toolbar uses pack manager
        self.Figure,self.Axes = plt.subplots() #figsize=(8, 4)
        
        self.Figure.tight_layout(pad=3.)
        self.Canvas = FigureCanvasTkAgg(self.Figure, master=self.FigureCanvasFrame)
        self.toolbar = NavigationToolbar2Tk(self.Canvas, self.FigureCanvasFrame)
        self.Canvas.get_tk_widget().pack(fill='both')


        # setting other widgets:
        #################################################################################
        # Type of the plot
        #################################################################################
        
        self.plotTypeLabel = tk.Label(self,text="Type of the plot")
        self.plotTypeLabel.grid(column=0,row=0,sticky="W")



        self.plotTypeCombobox = ttk.Combobox(self,values=list(self.plotTypes.keys()))
        self.plotTypeCombobox.current(0)
        self.plotTypeCombobox.config(state="readonly")

        self.plotTypeCombobox.bind("<<ComboboxSelected>>", self.plotTypeSelection)


        self.plotTypeCombobox.grid(column=0,row=1,sticky=("W"))

        #################################################################################
        # Additional data combo, controlled by plot functions
        #################################################################################
        self.plotAddDataLabel = tk.Label(self,textvariable=self.addDataTextStr)
        self.plotAddDataLabel.grid(column=1,row=0,sticky="W")

        self.addDataCombobox = ttk.Combobox(self)


        self.addDataCombobox.bind("<<ComboboxSelected>>", self.addDataComboboxSelection)
        # default, inactive
        self.addDataCombobox.config(state='disabled')
        self.addDataCombobox.grid(column=1,row=1,sticky=("W"))



        #################################################################################
        # Distribution Choice
        #################################################################################

        
        
        self.distroChoiceLabel = tk.Label(self,text="Select a distribution:")
        self.distroChoiceLabel.grid(column=2,row=0,sticky="W")

        distributionNames = calcBlock.getDistributionNames()

        self.distroCombobox = ttk.Combobox(self,values=distributionNames)
        # setting combo according to selected link:
        self.setSuggestedDistributionInCombobox()


        self.selectedDistribution = self.distroCombobox.get()
        self.distroCombobox.config(state="readonly")
        self.distroCombobox.grid(column=2,row=1,sticky="W")

        self.distroCombobox.bind("<<ComboboxSelected>>", self.distributionTypeSelection)

        # setting initail distro:
        self.selectedDistribution = self.calcBlock.getDistributionNames()[0]
        self.distroCombobox.set(self.selectedDistribution)


        ttk.Separator(self).grid(row=2,column=0,columnspan=3,sticky=("W","E"),pady=10)
        # # prow+=1
        # self.distroBestLabel = tk.Label(self,textvariable=self.distroBestDescription,foreground='blue')
        # self.distroBestLabel.grid(column=2,row=prow,sticky="W")
        
        # prow+=1
        # self.noteLabel = tk.Label(self,text="*Note, the same distribution function \n will be applied to all nodes",foreground='grey')
        # self.noteLabel.grid(column=1,row=prow,sticky="E")




        prow = 2
        #################################################################################
        # Put figure
        #################################################################################
        prow+=1
        self.FigureCanvasFrame.grid(column=0,row=prow,columnspan = 3,sticky=("W","E"))
        #################################################################################
        # Save data button
        #################################################################################
        prow+=1
        self.saveButton = tk.Button(self,text="Save data",command=self.saveData)
        self.saveButton.grid(column=2,row=prow)

        self.eColiThresholdsCheckBox = ttk.Checkbutton(self,text='E.Coli thresholds',variable=self.drawEColiThresholds,onvalue=True,offvalue=False, command=self._redraw)
        self.eColiThresholdsCheckBox.grid (column=1,row=prow)
        #by def disabled
        self.eColiThresholdsCheckBox.config(state="disabled")
        # initial graph:
        self._redraw()
        return
    
    def setSuggestedDistributionInCombobox(self):
        selectedLink = self.addDataCombobox.get()
        if selectedLink == "":
            return
        suggestedDistribution = self.calcBlock.getBestDistributionName(selectedLink)
        self.distroCombobox.set(suggestedDistribution)

    def addDataComboboxSelection(self,event=None) ->None:
        

        
        
        
        if self.addDataType == "Links":
            self.updateBestDistroDescription()     
            link = self.addDataCombobox.get()
        #set distribution:
            # populate distro combobox:

            distributionName = self.calcBlock.getCurentDistributionName(linkName=link)
            self.distroCombobox.set(distributionName)
            self.selectedDistribution  = distributionName

        # just run a graph function, using plot type:
        self.plotTypeSelection(None)
        return
    
    def changeAddDataManually(self,direction:str):
        if self.addDataCombobox.cget('state') == 'disabled':
            return #do nothing
        
        cvals = self.addDataCombobox['values']
        num_elements = len(cvals)
        current_choice = self.addDataCombobox.get()
        curr_position =cvals.index(current_choice)


        if direction == 'up' :
            if curr_position >0:
                self.addDataCombobox.set(cvals[curr_position-1])

        elif direction == 'down' :
            if curr_position <num_elements-1:
                self.addDataCombobox.set(cvals[curr_position+1])

        #update selection
        self.addDataComboboxSelection()
        return


    def plotTypeSelection(self,event) ->None:
        selectionName = self.addDataCombobox.get()
        # read the name
        selectionName = self.plotTypeCombobox.get()

        # disable E.Coli threshold if it is not Node boxplot
        if selectionName != "Node boxplot":
            self.eColiThresholdsCheckBox.config(state="disabled")
        else:
            self.eColiThresholdsCheckBox.config(state="normal")


        # run a graph function:
        self.plotTypes[selectionName]()

        # disable distro selection when required
        if not selectionName in self.distributionSupportedPlots:
            self.distroCombobox.config(state="disabled")
        else:
            self.distroCombobox.config(state="readonly")

        return
    def distributionTypeSelection(self,event) ->None:
        # read the name
        selectionName = self.distroCombobox.get()
        self.selectedDistribution = selectionName
        linkName = self.addDataCombobox.get()
        self.calcBlock.setCurentDistributionName(linkName,selectedDistribution=selectionName)
        # run a graph function:
        self._redraw()
        return
    
    def getSelectedDistribution(self,linkName = None)->str:
        #dumy
        if linkName == None:
            linkName = self.addDataCombobox.get()
        if linkName == "":
            return ""
        selectedDistribution = self.calcBlock.getCurentDistributionName(linkName)

        return selectedDistribution
    

    def histogram(self) ->None:
        

        if not self.isDataLoaded():
            return
        
        # Check if add data is a Link data:
        if not self.addDataType == "Links": #have to populate combobox of links #type not changed, preserve the selection:
            self.populateLinkCombobox()

        # reading the link name
        linkName = self.addDataCombobox.get()
        if linkName == "":
            return #no data, stopping the function
        
        averagedConcentrations,_ = self.calcBlock.getLinkConcentration(linkName)
        
        # default plot:
        #clear the plot
        self.Axes.clear()
        self.Axes.hist(averagedConcentrations)
        self.Axes.set_xlabel('C (#/l)')
        self.Axes.set_ylabel('n')
        self.Axes.grid(which='both')
        self.Figure.tight_layout()
        # print canvas
        self.Canvas.draw()
        self.toolbar.update()
        return
    def qmraBoxPLots(self,field:str) ->None:
        
        descriptionD = {"DALYs":"DALYs",
            "PinfCombined": r"$P_{ing}$",
            "PIllnessYear":r"$P_{Ill}/Year$"}

        upperLimit = {"DALYs":None,
            "PinfCombined": 1,
            "PIllnessYear":1}


        # Check if add data is a Link data:
        if not self.addDataType == "qmraPlot": 
            self.addDataCombobox.config(state='disabled')
            self.addDataType = "qmraPlot"

        if not self.isDataLoaded():
            return #no data
    
        links = self.calcBlock.getLinksNames()


        Q = []
        for linkName in links:
            Q.append(self.calcBlock.getQMRA_MonteCarloResults(linkName,field))


        #threshold value:
        thresholdValue = self.calcBlock.getThresholdValue(field)
        
        # quantiles for threshold testing
        QThresholdQuantile = []
        for linkName in links:
            if thresholdValue>0:
                QThresholdQuantile.append(self.calcBlock.getQMRA_MonteCarloResultsThresholdQuantile(linkName,field))
            else: #no thresholdValue value
                QThresholdQuantile.append(0) # don't bother computing threshold

        n = len(Q)
        x = [i for i in range(1,n+1)]
        # default plot:
        #clear the plot
        self.Axes.clear()
        boxPlotSerie = self.Axes.boxplot(x=Q,patch_artist=True,showfliers=False)
        if thresholdValue>0:
            self.Axes.plot([0,n+0.5],[thresholdValue,thresholdValue],'--r',label='Threshold')
            self.Axes.legend()


        self.Axes.set_xticks(x)
        self.Axes.set_xticklabels(links)
        self.Axes.set_ylim(bottom=0)
        if not upperLimit[field] == None:
            self.Axes.set_ylim(top=upperLimit[field])

        self.Axes.set_ylabel(descriptionD[field])
        
        
        
        # checking the order of value:
        minY = 9999
        maxY = 0
        # checking if medians are above or bellow threshold:

        for lin2d in boxPlotSerie['medians']:
            mval = lin2d.get_ydata()
            minY = min(min(mval),minY)
            maxY = max(max(mval),maxY)


        # checking if medians are above or bellow threshold:
        aboveThMask = []

        # for patch in boxPlotSerie['whiskers'][1::2]:
        #     mval = patch.get_path().vertices[:,1]
        #     aboveThMask.append(np.max(mval)>thresholdValue)   

        for val in QThresholdQuantile:
            aboveThMask.append(val>thresholdValue)   

        #coloring boxplots:
        for patch,flag in zip(boxPlotSerie['boxes'],aboveThMask):
            if flag:
                patch.set_facecolor(color='pink')
            else:
                patch.set_facecolor('lightgreen')

        
        if minY>0:
            minOrder = np.round(np.log10(minY))
        elif thresholdValue>0:
            minOrder = np.round(np.log10(thresholdValue/1e6))
        else:
            minOrder = -2

        ystep = 10**minOrder
        self.Axes.set_yscale('symlog',linthresh=ystep)

        self.Axes.grid(which='both')
        
        self.Axes.tick_params(axis="x",labelrotation=350)
        self.Figure.tight_layout()
        # print canvas
        self.Canvas.draw()
        self.toolbar.update()

        return
    def ecdf(self) ->None:
        

        if not self.isDataLoaded():
            return
        
        # Check if add data is a Link data:
        if not self.addDataType == "Links": #have to populate combobox of links #type not changed, preserve the selection:
            self.populateLinkCombobox()

        # reading the link name
        linkName = self.addDataCombobox.get()
        if linkName == "":
            return #no data, stopping the function
        
        p,q = self.calcBlock.getECDF(linkName)
        selectedDistro = self.getSelectedDistribution()

        
        # default plot:
        #clear the plot
        self.Axes.clear()
        ecdfPlot = self.Axes.plot(p,q,'k')
        #setting limits:
        lowY, highY =self.Axes.get_ylim()
        lowY = max(lowY,0)
        # setting limits:
        self.Axes.set_xlim([0,1])
        self.Axes.set_ylim([lowY,highY])

        if not selectedDistro == 'empirical':
            pd = self.calcBlock.calculateCDF(linkName,selectedDistro,vals=q)
            dcdfPlot = self.Axes.plot(pd,q,'b--')
            # stats string
            desc = self.calcBlock.getDistributionFormatedFitDescription(linkName,selectedDistro)
            #putting text somwhere in NW part of the plot:
            self.Axes.text(0.02,0.98*highY,desc,ha = "left",va = "top",color='b')
            self.Axes.legend(['ecdf','fitted'],loc = 'lower right',frameon=False)


        self.Axes.set_ylabel('C (#/l)')
        self.Axes.set_xlabel('cdf')
        self.Axes.grid(which='both')
        self.Figure.tight_layout()
        # print canvas
        self.Canvas.draw()
        self.toolbar.update()
        return
    def qmraXYPLots(self,field:str) ->None:


        if self.calcBlock.shapeFileFieldIndex is None:
            return
        XY = self.calcBlock.getShapeFileXY()
        # by default it could be a multipoint features.
        # converting it to single point features:
        X = []
        Y = []

        links = self.calcBlock.getLinksNames()


        Q = []
        for linkName in links:
            X.append(XY[linkName][0][0])
            Y.append(XY[linkName][0][1])

            qtab = self.calcBlock.getSQMRAMC_quatiles(linkName)

            Q.append(qtab[field].loc[0.5])

        self.Axes.clear()
        npX = np.array(X)
        npY = np.array(Y)
        npQ = np.array(Q)
        maskAboveTh = npQ>=self.calcBlock.ThresholdValuesD[field]
        maskBellow =np.logical_not(maskAboveTh)

        xyPlot1= self.Axes.plot(npX[maskAboveTh],npY[maskAboveTh],'.',color='pink')
        xyPlot2= self.Axes.plot(npX[maskBellow],npY[maskBellow],'.',color='lightgreen')
        self.Axes.grid(which='both')
        self.Axes.set_xlabel('X')
        self.Axes.set_ylabel('Y')

        #draw
        self.Canvas.draw()
        self.toolbar.update()


    def nodeBoxPlot(self) ->None:
        # Check if add data is a Link data:
        if not self.addDataType == "nodeBoxPlot": 
            self.addDataCombobox.config(state='disabled')
            self.addDataType = "nodeBoxPlot"

        if not self.isDataLoaded():
            return #no data
    
        links = self.calcBlock.getLinksNames()
        
        C = []
        for linkName in links:
            averagedConcentrations = self.calcBlock.getLinkConcentrationResampled(linkName)
            C.append(averagedConcentrations)
        n = len(C)
        x = [i for i in range(1,n+1)]
        # default plot:
        #clear the plot
        self.Axes.clear()
        self.Axes.boxplot(x=C,showfliers=False)
        self.Axes.set_xticks(x)
        self.Axes.set_xticklabels(links)
    

        self.Axes.set_ylabel('C (#/l)')
        self.Axes.grid(which='both')


        self.Axes.tick_params(axis="x",labelrotation=350)



        #E.Coli thresholds:

        if self.drawEColiThresholds.get():
            xmin,xmax = self.Axes.get_xlim()
            for val,label,col in zip(self.eColiThresholds,self.eColiThresholdsLabels,self.eColiThresholdsColors):
                self.Axes.axhline(y=val, color=col, linestyle='--')
                self.Axes.text(xmin+0.05*xmax , val*1.01, label, color=col)




        self.Figure.tight_layout()
        # print canvas
        self.Canvas.draw()
        self.toolbar.update()
        return

    def nodeBoxPlotRaw(self) ->None:
        # Check if add data is a Link data:
        if not self.addDataType == "nodeBoxPlot": 
            self.addDataCombobox.config(state='disabled')
            self.addDataType = "nodeBoxPlot"

        if not self.isDataLoaded():
            return #no data
    
        links = self.calcBlock.getLinksNames()
        C = []
        for linkName in links:
            averagedConcentrations,_= self.calcBlock.getLinkConcentration(linkName)
            C.append(averagedConcentrations)
        n = len(C)
        x = [i for i in range(1,n+1)]
        # default plot:
        #clear the plot
        self.Axes.clear()
        self.Axes.boxplot(x=C,showfliers=False)
        self.Axes.set_xticks(x)
        self.Axes.set_xticklabels(links)
    

        self.Axes.set_ylabel('C (#/l)')
        self.Axes.grid(which='both')


        self.Axes.tick_params(axis="x",labelrotation=350)



        #E.Coli thresholds:

        if self.drawEColiThresholds.get():
            xmin,xmax = self.Axes.get_xlim()
            for val,label,col in zip(self.eColiThresholds,self.eColiThresholdsLabels,self.eColiThresholdsColors):
                self.Axes.axhline(y=val, color=col, linestyle='--')
                self.Axes.text(xmin+0.05*xmax , val*1.01, label, color=col)




        self.Figure.tight_layout()
        # print canvas
        self.Canvas.draw()
        self.toolbar.update()
        return

    def saveConcentrationsAllNodes(self,fileName):
        #Saving concentrations used to plot the figure histograph
        if not self.addDataType == "nodeBoxPlot":
            return
                # reading the link name
        links = self.calcBlock.getLinksNames()
        tab = []
        columNames = []
        flag = True
        pdTab = pd.DataFrame()
        for linkName in links:
            averagedConcentrations,en= self.calcBlock.getLinkConcentration(linkName)
            
            if flag:
                flag = False
                pdTab['Event'] = en
            
            pdTab[linkName] = averagedConcentrations
        # assuming that same links are for all eventNames:

        pdTab.to_excel(fileName)
        return

    def saveConcentrationsAllNodesLogReduced(self,fileName):
        #Saving concentrations used to plot the figure histograph
        if not self.addDataType == "nodeBoxPlot":
            return
                # reading the link name
        links = self.calcBlock.getLinksNames()
        tab = []
        columNames = []

        pdTab = pd.DataFrame()

        for linkName in links:
            averagedConcentrations = self.calcBlock.getLinkConcentrationResampled(linkName)
            
            
            pdTab[linkName] = averagedConcentrations
        # assuming that same links are for all eventNames:

        pdTab.to_excel(fileName)
        return

    def saveConcentrations(self,fileName):
        #Saving concentrations used to plot the figure histograph
        if not self.addDataType == "Links":
            return
                # reading the link name
        linkName = self.addDataCombobox.get()
        if linkName == "":
            return #no data, stopping the function
        
        averagedConcentrations,caseName = self.calcBlock.getLinkConcentration(linkName)
        tab = pd.DataFrame({"Event":caseName,"Concentrations (#/l)":averagedConcentrations})
        tab.to_excel(fileName)
        return
    

    def isDataLoaded(self) -> bool:
        if len(self.calcBlock.SData) ==0:
            return False
        else:
            return True

    def saveData(self):
        if not self.isDataLoaded():
            return #no data
        file = fd.asksaveasfilename(initialfile = 'Results.xlsx',
            defaultextension=".xlsx",filetypes=[("xlsx sheet","*.xlsx"),('All files','*')])
        if file == '': #pusty
            return
        else:
            selectionName = self.plotTypeCombobox.get()
            self.saveDataTypes[selectionName](file)
            return
        

    def populateLinkCombobox(self):
        links = self.calcBlock.getLinksNames()
        if len(links)==0:
            links = [""] #no data
            self.addDataCombobox.config(state='disabled')
        else:
            self.addDataCombobox.config(state="readonly")

        self.addDataCombobox['values'] = links
        self.addDataCombobox.set(links[0])

        self.addDataTextStr = "Select a node"

        self.addDataType = "Links" #have to populate combobox of links 

        return
    def refresh(self):
        self.populateLinkCombobox()
        self._redraw()
        self.updateBestDistroDescription()
        return
    def updateBestDistroDescription(self):
        if self.addDataType == "Links": #can update the message
            linkName = self.addDataCombobox.get()
            bestDistroName = self.calcBlock.getBestDistributionName(linkName)
            if not bestDistroName == 'empirical':
                distroDescription = self.calcBlock.getDistributionFormatedFitDescription(linkName,bestDistroName)
                description = f"Best distribution {bestDistroName}" + "\n" +distroDescription
            else:
                description = 'Unable to perform K-S test, \n consider the empirical distribution'
            self.distroBestDescription.set(description)
        else:
            self.distroBestDescription.set("Use ecdf plot for selection of the distribution")
        return

    def _redraw(self):
        self.plotTypeSelection(None)
        return
    