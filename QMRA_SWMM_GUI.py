#!/usr/bin/env python3
"""
QMRA_SWMM_GUI.py - Tkinter Graphical User Interface for QMRA-SWMM.

Interactive desktop application for performing Quantitative Microbial Risk
Assessment (QMRA) on stormwater combined sewer overflow (CSO) events
simulated with SWMM (Storm Water Management Model).

Features:
- Load SWMM .out binary report files or pre-processed .xlsx exports
- Select overflow nodes/links (manually, from shapefile attributes, or .inp)
- Configure preventive measures / treatment options (log reductions)
- Choose exposure scenario (garden irrigation, municipal irrigation, toilet flushing, ...)
- Select pathogen / dose-response model (Campylobacter, Rotavirus, Cryptosporidium)
- Fit statistical distributions to simulated E. coli concentrations
- Run Monte Carlo QMRA (adjustable number of events & MC trials)
- Visualize results (CDFs, boxplots, maps via graphic frame)
- Export full Excel reports with quantiles, exceedance probabilities, DALYs
- Enrich shapefiles with risk metrics for GIS analysis

The GUI implements the methodology published in:
Szeląg et al. (2025), Science of the Total Environment 964:178552.

Authors:
  Adam Kiczko - coding & methods (adam_kiczko@sggw.edu.pl)
  Bartosz Szeląg - scientific methodology

Developed in cooperation with:
  Department of Science and Engineering of Materials, Environment and Urban Planning – SIMAU,
  Polytechnic University of Marche.

Funding:
  This work was supported by the Horizon Europe WATERUN Project,
  “Innovative methodology to prevent and mitigate diffuse pollution from urban water runoff”,
  which has received funding from the European Union by the Horizon Europe program
  under grant agreement n° 101060922.

Version: 1.4 (polished)
"""

import pandas as pd
import os as os

import tkinter as tk
# from tkinter import *
from tkinter import ttk
from tkinter import filedialog as fd
from tkinter import messagebox as msg
import ast as ast  # ast.literal_eval('[' + swmmRepFile.get()[1:-1] + ']')
import numpy as np

# shape file support
import shapefile as shp

from qmraGuiGraphicFrame import qmraGraphicFrame

# local modules
from CalculationBlock import calculationCore




class App(tk.Toplevel):
    def __init__(self,calcBlock: calculationCore = calculationCore()) -> None:
        super().__init__()
        self.title('QMRA SWMM 1.4')
        self.tk.call('tk', 'scaling', 0.95)
        

        # selection of QMRA options included in interface:
        self.optionsToGUI_PMO = ['o14','o15','o16','o17']

        #Dictionaries for different objects
        self.LabelsD = {}
        self.ButtonsD = {}
        self.EntrysD = {}
        self.CheckBoxesD = {}
        self.RadioButtonsD = {}
        self.ListBoxD = {}
        self.ScrollsD = {}
        self.ScalesD = {}
        self.ComboBoxes = {}
        # setting calculation block
        self.calcBlock = calcBlock

        # Additional variables"
            # dictionary of BooleanVars for preventive measure checkboxes
        self.preventiveOptionsControllersDict = {}
                # single exposure option:
        self.exposureOptionsController = tk.StringVar()
                # infection factor:
        self.InfectionFactorsVariable = tk.StringVar()
            # Node list
        self.nodeListBoxSelectedVars = tk.StringVar()
        #
        self.pathogenScalingFactors = (tk.DoubleVar(value=1.0),tk.DoubleVar(value=1.0))
        # linking the value with a callback (in spec method)
        # self.pathogenScalingFactor.trace_add('write',self.pathogenScalingTraceBack)
        
        # shp field
        self.shpField = tk.StringVar()
        # self.NodesToShpFields = {}

        #XLSX report
        self.qmraOutFile = "" #tk.StringVar()
        #progress bar:
        self.progresLabelText = tk.StringVar(value='...')
        # number of events:
        self.numberOfEvents = tk.IntVar(value=10)
        self.controlStrings = {}
        self.controlStrings["numberOfEventsControl"] = tk.StringVar(value="")

        self.numberOfMC = tk.IntVar(value=1000)
        self.controlStrings["numberOfMCControl"] = tk.StringVar(value="")

        self.MCbands = [0,1e4]

        #others vars:
        self.inFileFormat = ''
        
        self.headerFontStyle = ('bold',14)

        # input file/files
        self.swmmRepFile = tk.StringVar()

        self.saveQmraOutFilePointer = ""

        #loaded DATA:
        self.SData = {}
        self.isComputed = False


        # root configuration
        self.columnconfigure(0, weight=1)
        self.columnconfigure(2, weight=1)
        self.rowconfigure(0, weight=1)

        # mainFrame:
        self.mainFrame = tk.ttk.Frame(self, padding="3 3 12 12")
        self.mainFrame.grid(column=0, row=0, sticky=("W", "E","N","S"))

        self.mainFrame.columnconfigure(0,weight=1)

        # subreames for PMO/EO/IF
        self.subFramePMO = tk.ttk.Frame(self.mainFrame,padding="0 0 0 0")
        self.subFrameEO = tk.ttk.Frame(self.mainFrame,padding="0 0 0 0")
        self.subFrameIF = tk.ttk.Frame(self.mainFrame,padding="0 0 0 0")
        self.subFrameConcentrationCoefficient = tk.ttk.Frame(self.mainFrame,padding="0 0 0 0")

        # widgets
        self.PMOEntries = {}

        # Values:
        self.PMOVars =  {}
        # validator:
        self.simpleNumericValidator = self.register(self.validate_numeric_input_simple)

        #Row counter:
        prow = 0
        
        ## SWMM data file
        self.LabelsD['SWMMRepFileHead'] = ttk.Label( self.mainFrame, text="Data",font=self.headerFontStyle)
        self.LabelsD['SWMMRepFileHead'] .grid(row=prow,column=0,sticky=("W","E","N","S"))
        
        prow+=1
        ttk.Separator(self.mainFrame).grid(row=prow,column=0,sticky=("W","E"),pady=10)
        # SWMM file
        prow+=1
        self.EntrysD["swmmRepFile_entry"] = ttk.Entry(self.mainFrame, width=60, textvariable=self.swmmRepFile)
        self.EntrysD["swmmRepFile_entry"].grid(row=prow,column=0,  sticky=("N","S","W", "E"))

            # Open button
        prow+=1
        self.EntrysD["swmmRepFile_Open"] = \
        ttk.Button(self.mainFrame, text="Open SWMM .out files",command=self.openSWMMReportS)
        self.EntrysD["swmmRepFile_Open"].grid( row=prow,column=0, sticky=("N","S","W"))
        
        #xlsx file
        self.EntrysD["swmmXlsxFile_Open"] = \
        ttk.Button(self.mainFrame, text="Open .xlsx file", command=self.openXlsxOut)
        self.EntrysD["swmmXlsxFile_Open"].grid( row=prow,column=0, sticky=("N","S","E"))
        self.EntrysD["swmmXlsxFile_Open"]['state'] = "disabled"

        # QMRA:
        prow+=1
        ttk.Separator(self.mainFrame).grid(row=prow,column=0,sticky=("W","E"),pady=10)
 
        #Head label
        prow+=1
        self.LabelsD["QMRAHead"] = ttk.Label(self.mainFrame, text="QMRA settings")
        self.LabelsD["QMRAHead"].grid(row=prow,column=0,sticky=("W","E","N","S"))

         ## Preventive Measures Options
        prow+=1
        ttk.Separator(self.mainFrame).grid(row=prow,column=0,sticky=("W","E"),pady=10)
 
        prow+=1
        self.LabelsD["PMOHead"] = ttk.Label(self.mainFrame, text="Preventive Measures Options: LogReduction values")
        self.LabelsD["PMOHead"] .grid(row=prow,column=0,sticky=("W","E","N","S"))

        # get preventive measures and print them to self.preventiveOptionsControllersDict:
        prow = self.makePMO_CheckBoxes(prow)

         # Exposure Options
        prow+=1
        ttk.Separator(self.mainFrame).grid(row=prow,column=0,sticky=("W","E"),pady=10)
        prow+=1
        self.LabelsD["EPOHead"] = ttk.Label(self.mainFrame, text="Exposure Options")
        self.LabelsD["EPOHead"] .grid(row=prow,column=0,sticky=("W","E","N","S"))

        #populate radiobuttons for exposure option/way
        prow = self.makeEO_RadioButton(prow)

        # InfectionFactors
        prow+=1
        ttk.Separator(self.mainFrame).grid(row=prow,column=0,sticky=("W","E"),pady=10)
        ttk.Separator(self.mainFrame).grid(row=prow,column=1,sticky=("W","E"),pady=10)

        prow+=1
        self.LabelsD["IFHead"] = ttk.Label(self.mainFrame, text="Infection Factors")
        self.LabelsD["IFHead"].grid(row=prow,column=0,sticky=("W","E","N","S"))
        
        prow = self.makeIF_RadioButton(prow)
        
        ## Node selection list
        prow+=1
        ttk.Separator(self.mainFrame).grid(row=prow,column=0,sticky=("W","E"),pady=10)
        prow+=1
        self.LabelsD['NodeListHead'] = ttk.Label(self.mainFrame, text="Select SWMM output nodes:")
        self.LabelsD['NodeListHead'] .grid(row=prow,column=0,sticky=("W","E","N","S"))
        
        prow+=1
        self.ListBoxD["nodeListBox"] = tk.Listbox(self.mainFrame,selectmode=tk.MULTIPLE)
        self.ListBoxD["nodeListBox"].grid(row=prow,column=0,sticky=("W","E","N","S"))

        self.ScrollsD['nodesScroll'] = tk.Scrollbar(self.mainFrame)
        self.ScrollsD['nodesScroll'].grid(row=prow,column=0,sticky=("E","N","S"))
        # to make scroll working:
        self.ListBoxD["nodeListBox"].config(yscrollcommand=self.ScrollsD['nodesScroll'].set,selectmode='extended',exportselection=False,height=3)
        self.ScrollsD['nodesScroll'].config(command = self.ListBoxD["nodeListBox"].yview)

        self.ListBoxD["nodeListBox"].bind('<<ListboxSelect>>', self.items_selected)

         # select all button
        prow+=1
        self.ButtonsD["SelectAllNodes"] = ttk.Button(self.mainFrame, text="Select All     ", command=self.select_all_nodelistbox)
        self.ButtonsD["SelectAllNodes"].grid( row=prow,column=0, sticky=("N","S","W"))
        self.ButtonsD["ClearNodes"] = ttk.Button(self.mainFrame, text="Clear selection", command=self.deselect_all_nodelistbox)
        self.ButtonsD["ClearNodes"].grid( row=prow,column=0, sticky=("N","S","E"))
        
        
        # New button: select nodes with shp file:
        prow+=1
        ttk.Separator(self.mainFrame).grid(row=prow,column=0,sticky=("W","E"),pady=10)
        prow+=1
        self.ButtonsD["ReadShpFile"] = ttk.Button(self.mainFrame, text="Nodes from .shp/.inp file", command=self.openShpFile)
        self.ButtonsD["ReadShpFile"].grid( row=prow,column=0, sticky=("N","S","W"))
        self.ComboBoxes["SelectShpField"] = ttk.Combobox(self.mainFrame,textvariable=self.shpField)
        self.ComboBoxes["SelectShpField"].grid( row=prow,column=0, sticky=("N","S","E"))
        self.ComboBoxes["SelectShpField"]['state'] = 'disabled'
        self.ComboBoxes["SelectShpField"].bind("<<ComboboxSelected>>", self.shpFieldChange)
        
        # removing node entry (leaving as widget but not placing it)
        
        ####### beginning of blank widgets
        self.LabelsD['NodeSelectionBox'] = ttk.Label(self.mainFrame, text="Or type node names (comma separator, without spaces):")
        #self.LabelsD['NodeSelectionBox'].grid(row=prow,column=0,sticky=("W","E","N","S"))


        # manual node entry:
        #prow+=1
        self.EntrysD["node_entry"] = ttk.Entry(self.mainFrame, width=60, textvariable=self.nodeListBoxSelectedVars)
        #self.EntrysD["node_entry"].grid(row=prow,column=0,  sticky=("N","S","W", "E"))
        ####### end of blank widgets
        


        ####### new block
        

        prow = self.makePathogenScalingFrame(prow)
        
        ####### end of new block

        #excel out
        prow+=1
        ttk.Separator(self.mainFrame).grid(row=prow,column=0,sticky=("W","E"),pady=10)
        
        prow+=1
        self.LabelsD['QMRARes'] = ttk.Label(self.mainFrame, text="QMRA results .xlsx")
        self.LabelsD['QMRARes'].grid(row=prow,column=0,sticky=("W","E","N","S"))

        #QMRA entry
        prow+=1
        #self.EntrysD["qmraOutFile_entry"] = ttk.Entry(self.mainFrame, width=80, textvariable=self.qmraOutFile)
        # self.ButtonsD['RaportSave'] = ttk.Button(self.mainFrame, text="Compute and save as ... ", command=self.saveQMRAResults)
        # self.ButtonsD['RaportSave'] .grid( row=prow,column=0, sticky=("N","S","W","E"))

        # mod, only load the data:
        self.ButtonsD['LoadData'] = ttk.Button(self.mainFrame, text="Load data >>", command=self.loadData)
        self.ButtonsD['LoadData'] .grid( row=prow,column=0, sticky=("N","S","W","E"))


            # progress bar:
        prow+=1
        
        self.LabelsD["progresLabel"]=ttk.Label(self.mainFrame, textvariable=self.progresLabelText)
        self.LabelsD["progresLabel"].grid(row=prow,column=0,sticky=("W","E","N","S"))
    

        # separator on right:
        ttk.Separator(self.mainFrame,orient="vertical").grid(column=1, row=1, rowspan = prow-1, sticky=("N","S"))
        
     


        ### RIGHT PANEL
        self.rightFrame = tk.ttk.Frame(self, padding="3 3 12 12")
        
        self.rightFrame.grid(column=2, row=0, sticky=("W", "E","N","S"))
        
        self.rightFrame.columnconfigure(0,weight=1)
        self.rightFrame.columnconfigure(1,weight=2)

        # Righ title #two column frame
        rrow = 0
        self.LabelsD["uncertaintyModuleTitle"]=ttk.Label(self.rightFrame, text='Resampling settings',font=self.headerFontStyle)
        self.LabelsD["uncertaintyModuleTitle"].grid(row=rrow,column=0,columnspan=3,sticky=("W","E","N","S"))

        rrow+=1
        ttk.Separator(self.rightFrame).grid(row=rrow,column=0,columnspan=3,sticky=("W","E"),pady=10)


        #Plot data:
        rrow +=1
        self.graph = qmraGraphicFrame(self.rightFrame,calcBlock=self.calcBlock)
        self.graph.grid(row=rrow,column=0,columnspan=3,sticky=("W","E"))

        rrow+=1
        ttk.Separator(self.rightFrame).grid(row=rrow,column=0,columnspan=3,sticky=("W","E"),pady=10)
        # number of events:


        rrow+=1
        self.LabelsD["numberOfEvents"]=ttk.Label(self.rightFrame, text='Number of events in a year:')
        self.LabelsD["numberOfEvents"].grid(row=rrow,column=0,sticky=("W","N","S"))

        #validation commands:
        self.numberOfEventsValidator = (self.register(self.validate_numeric_input),'%P',"numberOfEventsControl")
        self.EntrysD["numberOfEvents"]=ttk.Entry(self.rightFrame,textvariable=self.numberOfEvents,validate='key',validatecommand=self.numberOfEventsValidator)
        self.EntrysD["numberOfEvents"].grid(row=rrow,column=1,columnspan=2,sticky=("W","N","S"))

        rrow+=1
        self.LabelsD["numberOfEventsControl"]=ttk.Label(self.rightFrame, textvariable=self.controlStrings["numberOfEventsControl"],foreground='red')
        self.LabelsD["numberOfEventsControl"].grid(row=rrow,column=1,columnspan=2,sticky=("W","N","S"))

         # number of MC size:
        rrow+=1
        self.LabelsD["numberOfMC"]=ttk.Label(self.rightFrame, text='Number of years for resampling:')
        self.LabelsD["numberOfMC"].grid(row=rrow,column=0,sticky=("W","N","S"))

        # skala dla mcSample
        self.ScalesD["MCn"] = tk.Scale(self.rightFrame, from_=self.MCbands[0], to=self.MCbands[1],variable=self.numberOfMC,orient="horizontal",bigincrement=500)
        self.ScalesD["MCn"].grid(row=rrow,column=1,columnspan=2,sticky=("W","N","S","E"))

        ##########################################################################
        #Buttons - recompute/save sample
        ##########################################################################
        rrow+=1
        ttk.Separator(self.rightFrame).grid(row=rrow,column=0,columnspan=3,sticky=("W","E"),pady=10)
        # number of events:
        
        
        rrow+=1
        self.ButtonsD["MCRecompute"] = tk.Button(self.rightFrame,text="Recompute QMRA",command=self.MonteCarloCompute)
        self.ButtonsD["MCRecompute"].grid(row=rrow,column=0,sticky=("W","N","S"))


        self.ButtonsD["MCSave"] = tk.Button(self.rightFrame,text="Save QMRA .xlsx",command=self.saveQMRAMCResults)
        self.ButtonsD["MCSave"].grid(row=rrow,column=1,sticky=("N","S"))

        # SHP save button
        self.ButtonsD["ShpSave"] = tk.Button(self.rightFrame,text="Save .SHP file",command=self.saveQMRAMCSHPResults)
        self.ButtonsD["ShpSave"].grid(row=rrow,column=1,sticky=("N","S","E"))
        # self.ButtonsD["ShpSave"]['state'] = "disabled"


        # self.numberOfMCValidator = (self.register(self.validate_numeric_input),'%P',"numberOfMCControl")
        # self.EntrysD["numberOfMC"]=ttk.Entry(self.rightFrame,textvariable=self.numberOfMC,validate='key',validatecommand=self.numberOfMCValidator)
        # self.EntrysD["numberOfMC"].grid(row=rrow,column=1,columnspan=2,sticky=("W","N","S"))

        # rrow+=1
        # self.LabelsD["numberOfMCInfo"]=ttk.Label(self.rightFrame, text = "(0 - without resampling)",foreground='grey')
        # self.LabelsD["numberOfMCInfo"].grid(row=rrow,column=0,sticky=("W","N","S"))

        # self.LabelsD["numberOfMCControl"]=ttk.Label(self.rightFrame, textvariable=self.controlStrings["numberOfMCControl"],foreground='red')
        # self.LabelsD["numberOfMCControl"].grid(row=rrow,column=1,columnspan=2,sticky=("W","N","S"))
        
        ##########################################################################
        #BINDS
        ##########################################################################
        self.bind('<Left>',self.keyboardLeftArrow)
        self.bind('<Right>',self.keyboardRightArrow)

        self.protocol("WM_DELETE_WINDOW", self.on_closing)
        return
    
    def on_closing(self):
        self.quit()

    # def pathogenScalingTraceBack(self,name,index,mode):
    #     valS = self.pathogenScalingFactor.get()

    #     try:
    #         val = float(valS)
    #         self.calcBlock.setPathogenScalingFactor(val)
    #     except ValueError:
    #         print(f'Wrong input for pathogen scaling "{valS}"')


    def saveQMRAMCResults(self):
        #QMRA MC sample report generator
        fdir = fd.asksaveasfilename(initialfile = 'QMRA.xlsx',
            defaultextension=".xlsx",filetypes=[("xlsx sheet","*.xlsx"),('All files','*')])
        if fdir == '': #pusty
            return
        self.saveQmraOutFilePointer = fdir
        
        if not self.isComputed:
            try:
                self.loadData()
            except Exception as e:
                msg.showerror(e)
                self.calcBlock.SData = {}
                return 1

            


        # saving excel
        if self.calcBlock.saveQMRAMCResults(fdir) ==0:
            msg.showwarning(title='Warning',message='Try recompute QMRA')



        return 
    
    def saveQMRAMCSHPResults(self):
        #QMRA MC sample report generator
        fdir = fd.asksaveasfilename(initialfile = 'QMRA.shp',
            defaultextension=".shp",filetypes=[("shp","*.shp"),('All files','*')])
        if fdir == '': #pusty
            return
        self.saveQmraOutFilePointer = fdir
        
        if not self.isComputed:
            try:
                self.loadData()
            except Exception as e:
                msg.showerror(e)
                self.calcBlock.SData = {}
                return 1

            


        # saving excel
        if self.calcBlock.saveQMRAMCResultsShapeFile(fdir) ==0:
            msg.showwarning(title='Warning',message='Try recompute QMRA')



        return 
    
    
    def MonteCarloCompute(self,*args)-> None:
        nMc = self.numberOfMC.get()
        nEvents = self.numberOfEvents.get()
                # reading user selections
        preventiveOptionsSetup = self.readPreventiveOptions()
        exposureOptionChoice = self.exposureOptionsController.get()
        infectionFactor = self.InfectionFactorsVariable.get()
        
        if not self.isComputed:
            try:
                self.loadData()
            except Exception as e:
                msg.showerror(e)
                return          
        # setting QMRA block:
        self.calcBlock.setPreventiveOptions(preventiveOptionsSetup)
        self.calcBlock.setExposureOptions(exposureOptionChoice)
        self.calcBlock.setInfectionFactor(infectionFactor)



        self.calcBlock.computeMCQMRA(nEvents = nEvents,nYears= nMc)
        
        
        # test/not working
        # for key in self.calcBlock.SQMRAMC:
        #     tab = pd.DataFrame(self.calcBlock.SQMRAMC[key])
        #     tab
        #     break

        # updating graph window"
        self.graph.refresh()
        return


    def keyboardLeftArrow(self,event):
        self.graph.changeAddDataManually('up')
        return
    def keyboardRightArrow(self,event):
        self.graph.changeAddDataManually('down')
        return
    
    def openShpFile(self,*args):
        file= fd.askopenfilename(filetypes=[("Shp files", "*.shp"),('All files','*')])
        
        
        if file == '': #pusty
            # ensure that self.ComboBoxes["SelectShpField"] is diabled
            self.ComboBoxes["SelectShpField"]['state'] = 'disabled'
            return
        
        try:
            self.calcBlock.setShapeFile(shp.Reader(file))
            shapeFile = self.calcBlock.shapeFile

            # populate self.ComboBoxes["SelectShpField"]['state']
            cfields = list([fld[0] for fld in shapeFile.fields[1:]])

            self.ComboBoxes["SelectShpField"]['values'] = []
            self.ComboBoxes["SelectShpField"]['values'] = cfields
            self.ComboBoxes["SelectShpField"].set(cfields[0])
            self.ComboBoxes["SelectShpField"]['state'] = 'readonly'

            # select nodes



                           

        except Exception as e:
            self.ComboBoxes["SelectShpField"]['state'] = 'disabled'
            return

    def shpFieldChange(self,*args):
        selectedShpField = self.shpField.get()
        self.calcBlock.setShapeFileField(selectedShpField)

        #unselect nodes:
        self.ListBoxD["nodeListBox"]['state'] = 'normal'    
        self.ListBoxD["nodeListBox"].selection_clear(0,"end")
        
        # clearing the dictionary of fields
        self.calcBlock.shapeFileField2NodeDict = {}
        #loop over all shp records:
        fieldCounter = 0

        R = self.calcBlock.getShapeFileRecords()
        for r in R:
            nodeIndex =0
            for node in self.ListBoxD["nodeListBox"].get(0,"end"):
                if "/" in node:
                    splitNode = self.calcBlock.makeNiceLinkName(node)#node.split('/')[1]
                else:
                    splitNode= 'DUMMYWRONGFIELNAME'

                if r== node or r == splitNode:
                    self.ListBoxD["nodeListBox"].select_set(nodeIndex,nodeIndex)
                    
                    #updating field dict 
                    self.calcBlock.shapeFileField2NodeDict[r] = splitNode
                    fieldCounter+=1
                    break
                nodeIndex+=1

        
        self.ListBoxD["nodeListBox"]['state'] = 'disabled'
        self.progresLabelText.set(f'Jointed {fieldCounter} shp fields')
        # loop over args:
        





    def saveQMRAResults(self,*args):
        # msg.showwarning(title="Warning",message="Not ready yet")
        
        fdir = fd.asksaveasfilename(initialfile = 'QMRA.xlsx',
            defaultextension=".xlsx",filetypes=[("xlsx sheet","*.xlsx"),('All files','*')])
        if fdir == '': #pusty
            return
        self.saveQmraOutFilePointer = fdir
        # self.qmraOutFile.set(str(fdir))


        # reading settings in checkboxes and radiinfectionFactorobuttons:
        
        # reading user selections
        preventiveOptionsSetup = self.readPreventiveOptions()
        exposureOptionChoice = self.exposureOptionsController.get()
        infectionFactor = self.InfectionFactorsVariable.get()
        
        if not self.isComputed:
            try:
                self.loadData()
            except Exception as e:
                msg.showerror(e)
                self.calcBlock.SData = {}
                return 1

            
        
        # setting QMRA block:
        self.calcBlock.setPreventiveOptions(preventiveOptionsSetup)
        self.calcBlock.setExposureOptions(exposureOptionChoice)
        self.calcBlock.setInfectionFactor(infectionFactor)
        # computing
        self.calcBlock.computeQMRASingleEvent()

        # saving excel
        # self.calcBlock.saveXLSXReportSingelEvent(fdir)

        return 0
    def readPreventiveOptions(self) -> list:
        preventiveOptionsSetup = []
        for po in self.preventiveOptionsControllersDict:#self.calcBlock.qmra.listPreventiveMeasuresOptions(printList=False): 
            if self.preventiveOptionsControllersDict[po].get():
                preventiveOptionsSetup.append(po)   
        return preventiveOptionsSetup
    

    def loadData (self) ->dict:
               # reading settings in checkboxes and radioInfectionFactorButtons:


        # exposureOptionChoice = self.exposureOptionsController.get()
        

        # getting selected nodes
        selectedKeys = self.getLinkSList()
        fileList = self.getFilesToBeReadList()


        if self.inFileFormat =='Excel':
            self.calcBlock. readXLSXData(keys = selectedKeys,fileList = fileList)
        else:
            self.calcBlock.readINPData(keys = selectedKeys,fileList = fileList)
        self.isComputed = True

        # fitting distributions:
        self.calcBlock.fitDistributionFunctions()
        self.MonteCarloCompute()
        ### refreshing the graph module
        self.graph.refresh()
        return



    def getLinkSList(self) -> list:
        inds = self.ListBoxD["nodeListBox"].curselection()
        keys = []
        for i in inds:
            keys.append(self.ListBoxD["nodeListBox"].get(i))
        if len(keys) <1 or keys[0]=='':
            msg.showerror("Error",message="At least one node have to be selected")
            return
        return keys


    def getFilesToBeReadList(self) -> list:

        S = {}
        SQMRA = {}
        #dictionary:
        # S[linksId][fileOut][Flow, Concetration, QMRA]

        


        # checking if SwmmRepFile is not saved as a  tuple/list (in str)
        fileNameList =self.swmmRepFile.get()


        if self.inFileFormat == 'Excel':
             fileList = [fileNameList]
        else:
            fileList = ast.literal_eval('[' + fileNameList[1:-1] + ']')
        
        return fileList    
    


    def select_all_nodelistbox(self):
        self.ListBoxD["nodeListBox"].select_set(0, "end")
        self.items_selected(None)

    def deselect_all_nodelistbox(self):
        self.ListBoxD["nodeListBox"].selection_clear(0,"end")
        self.items_selected(None)
        self.ListBoxD["nodeListBox"]['state'] = 'normal'
        # additionaly unload shapefile
        self.shapeFile=None
        self.ComboBoxes["SelectShpField"].values=[]
        self.ComboBoxes["SelectShpField"]['state'] = 'disabled'



    def makeIF_RadioButton(self,presentRow:int):
        IF = self.calcBlock.qmra.listInfectionFactors(printList=False)
        for vif in IF:
            # guzik
            presentRow +=1
            
            self.RadioButtonsD[vif] = ttk.Radiobutton(self.mainFrame,variable=self.InfectionFactorsVariable,value = vif, text=IF[vif])
            self.RadioButtonsD[vif] .grid(row = presentRow,column=0,sticky=("W"))

        #default value
        self.InfectionFactorsVariable.set(next(iter(IF)))

        return presentRow

    def items_selected(self,event):
        self.nodeListBoxSelectedVars.set("")
        inds = self.ListBoxD["nodeListBox"].curselection()
        s = ""
        k = 0
        for i in inds:
            if k == 0:
                s = s +  self.ListBoxD["nodeListBox"].get(i)
            else:
                s = s+',' +  self.ListBoxD["nodeListBox"].get(i)
            k+=1
        
        self.nodeListBoxSelectedVars.set(s)
        self.isComputed = False

        print(self.nodeListBoxSelectedVars.get())    
    
    def makeEO_RadioButton(self,presentRow:int):
        eo = self.calcBlock.qmra.listExposureOptions(printList=False)
        for e in eo:
            # guzik
            presentRow +=1

            self.RadioButtonsD[e] = ttk.Radiobutton(self.mainFrame,variable=self.exposureOptionsController,text=eo[e],value=e)
            self.RadioButtonsD[e].grid(row = presentRow,column=0,sticky=("W"))
        
        #default value
        self.exposureOptionsController.set(next(iter(eo)))
        
        return presentRow

    def makePMO_CheckBoxes(self,presentRow:int):
        # creating a sub-frame:
        
        #self.subFramePMO -- widget container for PMO

        self.subFramePMO.columnconfigure(0,weight=1)
        self.subFramePMO.columnconfigure(1,weight=1)
        self.subFramePMO.columnconfigure(2,weight=1)


        # reading pmo from calcBlock
        pmo = self.calcBlock.qmra.listPreventiveMeasuresOptions(printList=False)
        row = 0 # subFrame row counter

        
        self.LabelsD['PMO_LB'] = ttk.Label( self.subFramePMO, text="Min")
        self.LabelsD['PMO_UB'] = ttk.Label( self.subFramePMO, text="Max")
        
        self.LabelsD['PMO_LB'].grid(row = row,column=1,sticky=("W","E"))
        self.LabelsD['PMO_UB'].grid(row = row,column=2,sticky=("W","E"))


        for po in pmo:
            # guzik
            
            if not po in self.optionsToGUI_PMO:
                continue #not adding to interface
            row +=1


            
            self.preventiveOptionsControllersDict[po] = tk.BooleanVar(value=False)
            # Label:
            self.CheckBoxesD[po] = ttk.Checkbutton(self.subFramePMO,variable=self.preventiveOptionsControllersDict[po],text=pmo[po])
            self.CheckBoxesD[po].grid(row = row,column=0,sticky=("W"))


            # get values from calc block:

            PMOLogReductions = self.calcBlock.getPMOLogReductions()


            # entry fields:
            self.PMOEntries[po] = {}
            self.PMOVars[po] = {}
            
            
            
            #MIN
            minVal =PMOLogReductions[po][0]
            self.PMOVars[po]['min'] = tk.DoubleVar(value=minVal,name=f'{po},min')
            self.PMOEntries[po]['min'] = ttk.Entry(self.subFramePMO, width=10,textvariable =self.PMOVars[po]['min'],
                                                   validate='key',validatecommand=(self.simpleNumericValidator,"%P"))


            # = ttk.Entry(self.mainFrame, width=80, textvariable=self.swmmRepFile)
            self.PMOEntries[po]['min'].grid(row=row,column=1,  sticky=("W"))
            
            #max
            maxVal =PMOLogReductions[po][1]
            self.PMOVars[po]['max'] = tk.DoubleVar(value=maxVal,name=f'{po},max')
            self.PMOEntries[po]['max'] = ttk.Entry(self.subFramePMO, width=10,textvariable=self.PMOVars[po]['max'],validate='key',
                                                   validatecommand=(self.simpleNumericValidator,"%P"))
            
            
            
            # = ttk.Entry(self.mainFrame, width=80, textvariable=self.swmmRepFile)
            self.PMOEntries[po]['max'].grid(row=row,column=2,  sticky=("W"))


            # adding trace for value:

            # self.PMOVars[po]['min'].trace_add('write',lambda *args: self.calcBlock.setPMOLogReduction(po,0,self.PMOVars[po]['min'].get()))
            # self.PMOVars[po]['max'].trace_add('write',lambda *args: self.calcBlock.setPMOLogReduction(po,1,self.PMOVars[po]['max'].get()))
            
            
            self.PMOVars[po]['min'].trace_add('write',self.callbackForPMOVars)
            self.PMOVars[po]['max'].trace_add('write',self.callbackForPMOVars)

        # putting the sub-frame to the main Frame
        presentRow +=1
        self.subFramePMO.grid(row = presentRow,column=0,sticky=("W","E"))
        return presentRow

    def openSWMMReportS(self,*args):
        #try:
        fdir = fd.askopenfilenames()

        if len(fdir) ==0:
            return 1
        self.swmmRepFile.set(fdir)
        
        extract_data = self.calcBlock.readInpFile(fdir) #todo
        if extract_data is None:
            msg.showerror("Error",message="Wrong SWMM result file, it should be a binary *.out file")
        else:
            self.updateNodes(extract_data)
        

        self.inFileFormat = 'SWMM'
        self.progresLabelText.set('Multiple files')
        return 0
    
        
    def makePathogenScalingFrame(self,prow) ->int:
        prow+=1
        self.LabelsD['pathogenScalingFactor'] = ttk.Label(self.mainFrame, text="Scaling factor for pathogen concentrations")
        self.LabelsD['pathogenScalingFactor'].grid(row=prow,column=0,sticky=("W","E","N","S"))


        # manual node entry:
        
        #new code
        self.LabelsD['pathogenScalingFactorLower'] = ttk.Label(self.subFrameConcentrationCoefficient, text="Lower")
        self.LabelsD['pathogenScalingFactorUpper'] = ttk.Label(self.subFrameConcentrationCoefficient, text="Upper")
        
        self.LabelsD['pathogenScalingFactorLower'].grid(row=0,column=0,sticky=("W","E","N","S"))
        self.LabelsD['pathogenScalingFactorUpper'].grid(row=0,column=1,sticky=("W","E","N","S"))



        self.EntrysD["pathogenScalingFactorLower"] = ttk.Entry(self.subFrameConcentrationCoefficient, width=10, 
                                                               textvariable=self.pathogenScalingFactors[0],
                                                               validate='key',validatecommand=(self.simpleNumericValidator,"%P"))
        self.EntrysD["pathogenScalingFactorLower"].grid(row=1,column=0,  sticky=("N","S","W", "E"))
        
        self.EntrysD["pathogenScalingFactorUpper"] = ttk.Entry(self.subFrameConcentrationCoefficient, width=10, 
                                                               textvariable=self.pathogenScalingFactors[1],
                                                               validate='key',validatecommand=(self.simpleNumericValidator,"%P"))
        self.EntrysD["pathogenScalingFactorUpper"].grid(row=1,column=1,  sticky=("N","S","W", "E"))


        # adding trace value:
        # lower
        self.pathogenScalingFactors[0].trace_add('write',lambda *args: self.calcBlock.setPathogenScalingFactors(0,self.pathogenScalingFactors[0].get()))
        self.pathogenScalingFactors[1].trace_add('write',lambda *args: self.calcBlock.setPathogenScalingFactors(1,self.pathogenScalingFactors[1].get()))



        prow+=1
        self.subFrameConcentrationCoefficient.grid(row=prow,column=0,  sticky=("N","S","W", "E"))
        return prow

    def updateNodes(self,extract_data:list):
        # populating nodeListBox
        self.ListBoxD["nodeListBox"].delete(0,'end')
        i = -1
        for v in extract_data:
            i+=1
            self.ListBoxD["nodeListBox"].insert(i,v)

    def openXlsxOut(self,*args):
        #try:
        fdir = fd.askopenfilename(filetypes=[("Excel files", "*.xlsx")])
        if len(fdir) ==0:
            return 1
        self.swmmRepFile.set(fdir)
        
        extract_data = self.calcBlock.listLinksFromXlsxFile(fdir)
        if extract_data is None:
            msg.showerror("Error",message="Wrong result file, it should be a *.xlsx file")
        else:
            self.updateNodes(extract_data)

        self.inFileFormat = 'Excel'
        self.progresLabelText.set('Excel file .xlsx')    
        return 0

    # misc
    def validate_numeric_input(self,new_value,fieldName):
        if new_value.isdigit():
            self.controlStrings[fieldName].set("")
            return True
        elif new_value == "":
             self.controlStrings[fieldName].set("no integer number!")
             return True
        else:
            self.controlStrings[fieldName].set("no integer number!")
            return False

    def validate_numeric_input_simple(self,new_value):

        try:
            float(new_value)
        except:
            return False
        return True
            
    def callbackForPMOVars(self,var, index, mode)->None:

        field,subfield = var.split(',')
        value = self.PMOVars[field][subfield].get()
        if subfield == 'min':
            fieldIndex=0
        else:
            fieldIndex=1
        self.calcBlock.setPMOLogReduction(field,fieldIndex,value)
        #self.PMOVars[po]['min'].get()

if __name__ == "__main__":
    cblock = calculationCore()
    app = App(cblock)
    app.mainloop()