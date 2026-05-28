#!/usr/bin/env python3
"""
CalculationBlock.py - Core engine for QMRA-SWMM GUI application.

This module provides the calculationCore class that orchestrates:
  - Loading and parsing SWMM .out report files (via swmmtoolbox) and .inp files
  - Extraction of overflow volumes, flows, and E. coli concentrations at selected nodes/links
  - Statistical distribution fitting to simulated pathogen concentrations (normal, log-normal,
    GEV, Pareto, Gaussian Mixture, etc.) with goodness-of-fit testing (KS, Chi2, AD)
  - Monte Carlo QMRA simulations using the qmra module for multiple spillways
  - Integration with shapefiles / .inp for convenient node selection
  - Generation of Excel reports with quantiles, probabilities, and DALYs
  - Visualization hooks for the Tkinter GUI (via qmraGuiGraphicFrame)

It implements the full workflow described in:
Szeląg et al. (2025) "Towards stormwater reuse risk management plans: Methodology
and catchment scale evaluation of QMRA", Science of the Total Environment.

Authors:
  Adam Kiczko (primary coding + methods) - adam_kiczko@sggw.edu.pl
  Bartosz Szeląg (scientific methods)

Developed in cooperation with:
  Department of Science and Engineering of Materials, Environment and Urban Planning – SIMAU,
  Polytechnic University of Marche.

Funding:
  This work was supported by the Horizon Europe WATERUN Project,
  “Innovative methodology to prevent and mitigate diffuse pollution from urban water runoff”,
  which has received funding from the European Union by the Horizon Europe program
  under grant agreement n° 101060922.

Dependencies: swmmtoolbox, pandas, numpy, scipy, pyshp, openpyxl (for xlsx export)
"""

from qmra import qmra
from swmmtoolbox import swmmtoolbox
import pandas as pd
import numpy as np
import os
import scipy.stats as stats
import shapefile as shp


class calculationCore:
    """
    Central calculation engine for the QMRA-SWMM tool.

    Manages the complete pipeline from SWMM binary output files to health-risk
    metrics (annual infection probability, DALYs) via Monte Carlo simulation.

    Main responsibilities:
    - SWMM result ingestion (readSWMMReport, readINPData, readXLSXData)
    - Statistical modeling of E. coli / pathogen concentrations per overflow node
    - Fitting and selection of theoretical distributions
    - Monte Carlo propagation of uncertainty (concentrations + log reductions)
    - Excel report generation and shapefile attribute enrichment
    - Exposure to the Tkinter GUI for interactive scenario definition

    The class holds:
        self.SData          : raw SWMM extracted time series
        self.DistroFits     : fitted distribution objects per link
        self.DistroSelections: user-chosen distribution per link
        self.QMRAMonteCarlo : MC samples and QMRA results per link
        self.qmra           : instance of the qmra calculator
    """

    def __init__(self) -> None:
        # QMRA calculation engine
        self.qmra = qmra(parameterFile="qmra.json")

        # Data containers
        self.SData = {}          # loaded SWMM/raw concentration data
        self.SQMRA = {}          # legacy QMRA results structure (deprecated)
        self.SQMRAMC = {}        # QMRA results from Monte Carlo samples
        self.DistroFits = {}     # fitted scipy.stats distributions per link
        self.DistroSelections = {}  # LinkName -> chosen distribution name

        self.setDistributionFunctions()  # populates self.distributionFunctionsD

        # Scaling (kept for backward compatibility; concentration factor now from ranges)
        self.pathogenScalingFactor = 1.0
        self.pathogenScalingFactorsRanges = [1.0, 1.0]

        self.sConcentrationMCSample = {}
        self.QMRAMonteCarlo = {}

        # Shapefile support for node selection
        self.shapeFile = None
        self.shapeFileField = None
        self.shapeFileFieldIndex = None
        self.shapeFileField2NodeDict = {}

        # Risk thresholds (WHO 10^-6 DALYs pppy; US EPA ~10^-4 infection pppy)
        self.ThresholdValuesD = {'DALYs': 1e-6, 'PinfCombined': 1e-4}

        # Default quantiles for reporting
        self.quantilesIntervals = [0.025, 0.05, 0.25, 0.5, 0.75, 0.95, 0.975]

        # Preventive Measures Options (PMO) log reductions for MC bounds
        self.PMOLogReductions = self.qmra.listLogReductions()
        self.PMOLogReductionsDefault = self.qmra.listLogReductions()

    # SWMM reader

    def readInpFile(self,fdir0: str | tuple | list) -> list | None:
        # keys to be excluded from the list:
        swmm_exclude_keys = [   'Air_temperature',
                                'Capacity',
                                'Depth_above_invert',
                                'Dry_weather_inflow',
                                'Evaporation_infiltration',
                                'Evaporation_loss',
                                'Evaporation_rate',
                                'Flow_depth',
                                'Flow_leaving_outfalls',
                                'Flow_lost_flooding',
                                'Flow_lost_to_flooding',
                                'Flow_rate',
                                'Flow_velocity',
                                'Froude_number',
                                'Groundwater_elevation',
                                'Groundwater_inflow',
                                'Groundwater_outflow',
                                'Hydraulic_head',
                                'Infiltration_loss',
                                'Lateral_inflow',
                                'Potential_PET',
                                'Rainfall',
                                'RDII_inflow',
                                'Runoff',
                                'Runoff_rate',
                                'Snow_depth',
                                'Soil_moisture',
                                'Total_inflow',
                                'Total_lateral_inflow',
                                'User_direct_inflow',
                                'Volume_stored_ponded',
                                'Volume_stored_water']

        if type(fdir0 ) is tuple or type(fdir0) is list:
            fdir = fdir0[0]
        else:
            fdir = fdir0
        

        try:
            valist = swmmtoolbox.catalog(fdir,'node')#'link') # swmmtoolbox.listvariables(fdir)
            # swmmtoolbox.catalog(fdir,'link')
            extract_data = []

            for vi in valist:
                if vi[2] not in swmm_exclude_keys:
                    if vi [0] in ['node','link']:
                        extract_data.append(vi[0] + '/' + vi[1] + '/' + vi[2])


            # dat = swmmtoolbox.extract(fdir,['link','5', 'E.COLI'])
            print(extract_data)
            
            
            return extract_data


        except:
            return None
    
    def setPathogenScalingFactor(self, value:float):
        self.pathogenScalingFactor = value
    
    def setPathogenScalingFactors(self, index:int,value:float):
        # index = 0 for lower band,
        # index = 1 for upper band,
        self.pathogenScalingFactorsRanges[index] = value
        #updating pathogenScalingFactor (obsolete!):
        mval = (self.pathogenScalingFactorsRanges[0] + self.pathogenScalingFactorsRanges[1])/2

        self.setPathogenScalingFactor(mval)
    def getPathogenScalingFactors (self,index:int):
        return self.pathogenScalingFactorsRanges[index]


    def setShapeFile(self,shpFile )-> None:
        self.shapeFile = shpFile
        return
    def setShapeFileField(self,selectedShpField:str):
        
        self.shapeFileField = None
        self.shapeFileFieldIndex = None
        k=0
        for sfields in self.shapeFile.fields[1:]: #deletion flag is not a field
            if sfields[0] == selectedShpField:
                self.shapeFileField = selectedShpField
                self.shapeFileFieldIndex = k
                break
            k+=1
    def getShapeFileRecords(self)->list:
        if self.shapeFileFieldIndex is None:
            return []
        
        R = []
        for r in self.shapeFile.records():
            R.append(r[self.shapeFileFieldIndex])
        return R

    def getShapeFileXY(self)->dict:
        #not it can by mutltipoint feature
        if self.shapeFileFieldIndex is None:
            return []
        XY = {}
        
        for r in self.shapeFile.shapeRecords():
            shapeFld = r.record[self.shapeFileFieldIndex]
            if shapeFld in self.shapeFileField2NodeDict:
                node = self.shapeFileField2NodeDict[shapeFld]
                XY[node] = r.shape.points

        return XY


    def listLinksFromXlsxFile(self, fdir0: str | tuple | list) -> list | None:
        if type(fdir0 ) is tuple or type(fdir0) is list:
            fdir = fdir0[0]
        else:
            fdir = fdir0
        

        try:
            
            excelTab,exFlds = self.readXLSXtab(fdir)
            valist =  list(excelTab[exFlds['Link']].unique())


            # valist = swmmtoolbox.catalog(fdir,'link') # swmmtoolbox.listvariables(fdir)
            # swmmtoolbox.catalog(fdir,'link')
            extract_data = []

            for vi in valist:
                extract_data.append(vi)

            return extract_data
            

        except:
            
            return None

    def readXLSXtab (self,fdir:str) ->list:
        excelFields = {'Time':'',
                       'Link': '',
                       'Flow': '',
                       'Concentration': '' }
        excelTab = pd.read_excel(fdir)
        colNames = excelTab.columns
        # dictionary od column names
        for efld in excelFields:
            for cn in colNames:
                if  efld in cn:
                    excelFields[efld] = cn
                    break #loop cn
        # reading links:
        return (excelTab,excelFields)

    def makeNiceLinkName(self,val:str)->str:
        #maka nice link name:
        if "/" in val:
            splitVal = val.split('/')
            niceLinkName = splitVal[1]
        else:
            niceLinkName = val

        return niceLinkName
    def readINPData(self,keys:list,fileList:list)->dict:
        
        S = {}
        # excel headers:

        licznik = 0
        





        for fileOut in fileList:
            # tworze ladna nazwe pliku
            
            niceFileName = os.path.basename(fileOut)[:-4]

            # odczytanie listy, gdy jest to lista..

            for k in keys:
                

                val = k.split('/')
                valQ = val[0:-1] + ["Total_inflow"]#["Flow_rate"] # reading flow rate
                # 
                niceLinkName = self.makeNiceLinkName(k) #val[1] #Sprawdzić to!
                # D.append(swmmtoolbox.extract(fileOut,val))
                concentrations = swmmtoolbox.extract(fileOut,val)
                # Flow.append(swmmtoolbox.extract(fileOut,valQ))
                flows = swmmtoolbox.extract(fileOut,valQ)
                # if succesful, add a key to the structure
                # file and node
                

                if niceLinkName not in S.keys():
                    S[niceLinkName] = {}
                if  niceFileName not in S[niceLinkName].keys():
                    S[niceLinkName][niceFileName] = {}
                        # for Concentrations, Flows, etc.
                # storing:
                S[niceLinkName][niceFileName]['Flow'] = flows
                S[niceLinkName][niceFileName]['Concentration'] = concentrations#*self.pathogenScalingFactor
                S[niceLinkName][niceFileName]['Pathogen name'] = val[-1]
                # S[niceLinkName][niceFileName]['QMRA pathogen choice'] = listOfInfectionFactors[infectionFactor]

                licznik +=1
                # progress = (100*int(licznik/(nfiles+nkeys)))
                # progresLabelText.set(f"Computing {progress} %")



        #calculating mean concentrations:
        for link in S:
            # QMRA must be performed after loading concentrations
            for case in S[link]:
                concetration = S[link][case]['Concentration']
                flow = S[link][case]['Flow'] 
                concetration_flow = concetration.iloc[:,0]*flow.iloc[:,0]
                sum_concetration_flow = concetration_flow.sum()
                sum_flow = float(flow.sum().iloc[0])
                mean_concetration = sum_concetration_flow/sum_flow

                #INP TIMT
                Dt = pd.DataFrame(flow.index)
                TimeS = Dt.apply(lambda x: (x -Dt.iloc[0,0]).astype("timedelta64[s]").astype('int') )
                volume = np.trapz(flow.iloc[:,0],TimeS.iloc[:,0])/1e3
            
                # adding to the dict:
                #S[link][case]['QMRA'] = [m.calculateAll(mean_concetration)]
                S[link][case]['Flow volume [m3]'] = volume
                S[link][case]['Mean pathogen concentration'] = mean_concetration
 


        self.SData = S
        return
    def readXLSXData(self,keys:list,fileList : list)->dict:
        
        excelTab,exFlds = self.readXLSXtab(fileList[0])

        S = {}

        #if excel read it now:


        for fileOut in fileList:
            # tworze ladna nazwe pliku
            
            niceFileName = os.path.basename(fileOut)[:-4]

            # odczytanie listy, gdy jest to lista..

            for k in keys:

                #excel file
                niceLinkName=k
                
                mask = excelTab[exFlds['Link']] == k
                concentrations=pd.DataFrame(excelTab[exFlds['Concentration']][mask])
                flows=pd.DataFrame(excelTab[exFlds['Flow']][mask])
                Time = pd.DataFrame(excelTab[exFlds['Time']][mask])
                val=[k, '']#pd.DataFrame(np.ones_like(concentrations)*np.NaN)]

                if niceLinkName not in S.keys():
                    S[niceLinkName] = {}
                if  niceFileName not in S[niceLinkName].keys():
                    S[niceLinkName][niceFileName] = {}
                        # for Concentrations, Flows, etc.
                # storing:
                S[niceLinkName][niceFileName]['Flow'] = flows
                S[niceLinkName][niceFileName]['Concentration'] = concentrations #* self.pathogenScalingFactor
                S[niceLinkName][niceFileName]['Pathogen name'] = val[-1]
                # S[niceLinkName][niceFileName]['QMRA pathogen choice'] = listOfInfectionFactors[infectionFactor]
                
                # if inFileFormat.get() == "Excel":
                S[niceLinkName][niceFileName]['Time'] = Time
        
         #calculating mean concentrations:
        for link in S:
            # QMRA must be performed after loading concentrations
            for case in S[link]:
                concetration = S[link][case]['Concentration']
                flow = S[link][case]['Flow'] 
                concetration_flow = concetration.iloc[:,0]*flow.iloc[:,0]
                sum_concetration_flow = concetration_flow.sum()
                sum_flow = float(flow.sum())
                mean_concetration = sum_concetration_flow/sum_flow

                
                #EXCEL TIME
                Time = S[link][case]['Time']
                volume = np.trapz(flow.iloc[:,0],Time.iloc[:,0])/1e3

                # storing to the dict:
                #S[link][case]['QMRA'] = [m.calculateAll(mean_concetration)]
                S[link][case]['Flow volume [m3]'] = volume
                S[link][case]['Mean pathogen concentration'] = mean_concetration

        self.SData = S
        return


    def setPreventiveOptions(self,preventiveOptionsSetup:list):
        self.qmra.setPreventiveMeasuresOptions(preventiveOptionsSetup)
        return
    def setExposureOptions(self,exposureOptionChoice:str):
        
        self.qmra.setExposureOption(exposureOptionChoice)
        return
    def setInfectionFactor(self,infectionFactor:str):
        self.qmra.setInfectionFactor(infectionFactor)
        return



    # def computeQMRASingleEvent(self)-> int:
    #     #obsolete? 
    #     m = self.qmra
    #     if len(self.SData)==0:
    #         return 0 #missing data
        
    #     S = self.SData
    #     #options of QMRA should have been set before running the function!
        

    #     for link in S:
    #         # QMRA należy zrobić po wczytaniu koncentracji
    #         listaMeanKoncentracji = []
    #         for case in S[link]:
    #             meanConcentration = S[link][case]['Mean pathogen concentration'] 
    #             listaMeanKoncentracji.append(meanConcentration)
                
    #         listaMeanKoncentracjiMl = np.array(listaMeanKoncentracji)/1000 # ml, swmm podaje w l
    #         self.SQMRA[link] = m.calculateAll(listaMeanKoncentracjiMl) 

        
    #     return 1 #OK
        
    def getSQMRAMC_quatiles(self,nodeName:str) -> pd.DataFrame:
        fieldsToBeSaved = ['DALYs','PinfCombined','PIllnessYear']
        dList = {}
        for field in fieldsToBeSaved:
            dList[field] = self.SQMRAMC[nodeName][field]
        
        tab = pd.DataFrame(dList)
        qtab = tab.quantile(self.quantilesIntervals)
        # adding Reduced concentration quantiles
        ctabR = self.getReducedConcentrations_quantiles(nodeName)
        # ctab.set_axis(['C_raw'],axis=1)
        ctabR=ctabR.set_axis(["Reduced averaged SWMM concentrations"],axis=1) #spr
        resTab = pd.concat([qtab,ctabR], axis=1)
        return resTab
    def getReducedConcentrations_quantiles(self,nodeName:str) -> pd.DataFrame:
        vals = self.getLinkConcentrationResampled (nodeName) 
        q = np.quantile(vals,self.quantilesIntervals)
        qtab = pd.DataFrame(q,index=self.quantilesIntervals)
        return qtab

    
    def getRawConcentrations_quantiles(self,nodeName:str) -> pd.DataFrame:
        # fieldsToBeSaved = ['DALYs','PinfCombined','PIllnessYear']
        # dList = {}
        # for field in fieldsToBeSaved:
        #     dList[field] = self.SQMRAMC[nodeName][field]
        vals,_ = self.getLinkConcentration(nodeName) 
        tab = pd.DataFrame(vals,columns = ["Averaged SWMM concentrations"])
        qtab = tab.quantile(self.quantilesIntervals)
        return qtab


    def saveQMRAMCResults(self,fileName:str)->int:
        #new save function
        if len(self.SQMRAMC)==0:
            return 0 #missing data

        # XLSX file will be organized in sheets named after nodes
        # in excel file quantiles of selected features will be stored
        
        #QMRA settings tab:
        D = self.getQMRASettings()
        #check max size od d list:
        maxListLength = len(D['Preventive Options'])
        #might be a zero!
        tableLength = max(1,maxListLength)


        tab = pd.DataFrame(index = range(tableLength),columns = list(D.keys()))
        for d in D:
            if type(D[d]) is list:
                for i in range(maxListLength):
                    if len(D[d]) <i-1:
                        break
                    tab[d].iloc[i] = D[d][i]

            else:
                tab[d].loc[0] = D[d]



        with pd.ExcelWriter(fileName) as writer:
            # write data frames to separate sheets
            for node in self.SQMRAMC:
                qtab = self.getSQMRAMC_quatiles(node)
                ctab = self.getRawConcentrations_quantiles(node)
                # ctabR = self.getReducedConcentrations_quantiles(node)
                # ctab.set_axis(['C_raw'],axis=1)
                # ctabR=ctabR.set_axis(["Reduced "+ctab.columns[0]],axis=1) #spr
                resTab = pd.concat([qtab,ctab], axis=1)
                resTab.to_excel(writer, sheet_name=node, index=True)
            #get QMRA settings:
            tab.to_excel(writer,sheet_name='QMRA settings', index=False)
            


        return 1 #OK
    
    def saveQMRAMCResultsShapeFile(self,fileName:str)->int:
        #new save function
        if len(self.SQMRAMC)==0 or self.shapeFile is None:
            return 0 #missing data

        # Shape File  will store similiar data as XLSX
        
        #QMRA settings tab:
        D = self.getQMRASettings()
        #check max size od d list:
        settingsString = D['settings']

        #new fields to be saved:
        fieldsToBeSaved = ['DALYs','PinfCombined','PIllnessYear',"Reduced averaged SWMM concentrations"]
        fieldsNames = ['DL','Pif','Pil',"Crd"]
        #+quantiles:
        quantiles=self.quantilesIntervals
        newFieldsNames= []
        for fld,shortFieldName in zip(fieldsToBeSaved,fieldsNames):
            #shortFieldName= "".join([char for char in fld if char.isupper()])
            for q in quantiles:
                sq = f"_q{q:.3f}".replace('.',"")
                newFieldsNames.append(shortFieldName+sq)

        # newFieldsNames.append('QMRA_settings')
        # working with shape files:
        sfinput = self.shapeFile
        with shp.Writer(fileName) as w:

            # Copy the fields from the input file to the output file
            for fld in sfinput.fields:
                w.field(*fld)
            
            # Add a new fields:
            for nfld in newFieldsNames:
                w.field(nfld, 'F', decimal=30) 
            #adding settings field
            w.field('QMRA_settings', 'C', size=250)     

            shapeNodeIndex = self.shapeFileFieldIndex

            # Copy the shapes and records from the input file to the output file
            for i in range(len(sfinput.shapes())):
                # only present in the dict
                sourceShapeNode = sfinput.records()[i][shapeNodeIndex]
                if not sourceShapeNode in self.shapeFileField2NodeDict:
                    continue #not coping if there was no joint
                
                
                
                # coping shape:
                w.shape(sfinput.shape(i))

                # reading quantile tab from tha SQMRMC:
                node = self.shapeFileField2NodeDict[sourceShapeNode]
                qtab = self.getSQMRAMC_quatiles(node)
                newShpRecords = []
                # Generate list of new records from qtab:
                for scol in fieldsToBeSaved:
                    for irow in range(len(quantiles)): #loop aver rows
                        newShpRecords.append(qtab[scol].iloc[irow])
                # settings:
                newShpRecords.append(settingsString)
                        
                #writing new fields:
                w.record(*list(sfinput.record(i)), *newShpRecords) # Modify this line

            
        return 1 #OK


    def getQMRASettings(self)->dict:
        D = {}
        
        prevetiveOptions = self.qmra.preventingOptions
        pathogenScalingFactors = self.pathogenScalingFactorsRanges
        pathogen = self.qmra.infectionFactor
        exposureRoute = self.qmra.exposureOption
        
        D['Pathogen name'] = pathogen + ":" + self.qmra.listInfectionFactors()[pathogen]
        D['Pathogen scaling factor for concentrations (lower)'] = pathogenScalingFactors[0]
        D['Pathogen scaling factor for concentrations (upper)'] = pathogenScalingFactors[1]
        D['Exposure route'] = exposureRoute + ":" + self.qmra.listExposureOptions()[exposureRoute]
        D['Preventive Options'] = []
        D['Lower values of Log Reductions'] = []
        D['Upper values of Log Reductions'] = []
        # general option description:
        D['settings'] =''
        D['settings'] +=f"Pathogen={pathogen},pat.scaling={pathogenScalingFactors},e.route={exposureRoute},prev.opt=["



        
        firstFlag = True
        for po in prevetiveOptions:
            lL,uL = self.PMOLogReductions[po]
            D['Preventive Options'].append(po + ":" + self.qmra.listPreventiveMeasuresOptions()[po])
            D['Lower values of Log Reductions'].append(lL)
            D['Upper values of Log Reductions'].append(uL)
            if firstFlag:
                D['settings'] += po
                firstFlag = False
            else:
                D['settings'] += "," + po
        D['settings'] += "]"    
        return D
    
    def saveXLSXReportSingelEvent(self,fdir:str):
        # old obsolete

        #try:
        
        S = self.SData
        SQMRA = self.SQMRA
        #Qmra:
        m = self.qmra
        ## Setting preventive options in QMRA:
        infectionFactor = m.listInfectionFactors(printList=False)[m.infectionFactor]
        infectionFactorKey = m.infectionFactor
        exposureOptionKey = m.exposureOption
        exposureOption = m.listExposureOptions(printList=False)

        preventingOptionsKeys = m.preventingOptions


        # zapis raportu:
        # linie to zdarzenia/pliki
        # link id
        # Vtot overflow (m3) volume
        # weighted average concentration of pathogen
        # pathogen name
        colNames = ['N. rain event','SWMM file','N. link', 'Vtot overflow (m3)','Pathogen Name','QMRA Pathogen selection', 'Weighted average concentration of pathogen','Exposure option','Pinf','Pill','DALYs','Infection Factor Settings','Exposure Option Settings','Preventive Option Settings']

        # generating report:
        raport = pd.DataFrame(columns=colNames)
        raport_index = 0
        
        
        optionsWriteFlag = True # by zapisac opcje tylko raz
        for link in S:
                
                k = 0
                for case in S[link]:
                    k+=1
                    row = []
                    # 'N. rain event'
                    row.append(k)
                    # 'SWMM file
                    row.append(case)
                    # 'N. link'
                    row.append(link)
                    #'Vtot overflow (m3)'
                    row.append(S[link][case]['Flow volume [m3]'])
                    # 'Pathogen Name'
                    row.append(S[link][case]['Pathogen name'])
                    if k ==1:
                        row.append(infectionFactor) #zmienić
                    else:
                        row.append(np.NaN)
                    # 'Weighted average concentration of pathogen'
                    row.append(S[link][case]['Mean pathogen concentration'])
                    
                    # new module:
                    #Pinf
                    row.append(exposureOption[exposureOptionKey])
                    row.append(SQMRA[link]['Pinf'][k-1])
                    # Old wrong code
                    # if k ==1:
                    #     row.append(SQMRA[link]['PIllnessYear'])
                    #     row.append(SQMRA[link]['DALYs'])
                    # else:
                    #     row.append(np.nan)
                    #     row.append(np.nan)
                    if k ==1:
                        row.append(SQMRA[link]['PIllnessYear'])
                        row.append(SQMRA[link]['DALYs'])
                    else:
                        row.append(np.NaN)
                        row.append(np.NaN)

                    # saves the setting for easier later work
                    if optionsWriteFlag:
                        # infection Factor
                        row.append(infectionFactorKey)
                        #exposure Options
                        row.append(exposureOptionKey)
                        # preventive measures
                        row.append(''.join(p+',' for p in preventingOptionsKeys)[:-1])
                        
                        optionsWriteFlag = False

                    else:
                        row.append(np.nan)
                        row.append(np.nan)
                        row.append(np.nan)

                    
                    raport.loc[raport_index] = row
                    raport_index+=1


        with pd.ExcelWriter(fdir) as xfid:
            # nameResult = 'SWMM'
            nameQMRA = 'Single Event Res'
            # resTab = pd.DataFrame()            
            
            raport.to_excel(xfid,sheet_name=nameQMRA)
        return 0 #OK
    

    def getLinksNames(self)->list:
        return list(self.SData.keys())
    
    
    def getLinkConcentration(self,linkName:str)->tuple[list,list]:
        listaMeanKoncentracji = []
        caseName = []
        for case in self.SData[linkName]:
            meanConcentration = self.SData[linkName][case]['Mean pathogen concentration']
            listaMeanKoncentracji.append(meanConcentration)
            caseName.append(case)
        return listaMeanKoncentracji,caseName
    
    def getLinkConcentrationResampled(self,linkName:str)->np.array:
        arraySize = self.sConcentrationMCSampleReduced[linkName].shape
        return np.reshape(self.sConcentrationMCSampleReduced[linkName],arraySize[0]*arraySize[1])
        



    def getQMRA_MonteCarloResults(self,linkName:str,field:str)->np.ndarray :
        return self.SQMRAMC[linkName][field]
    
    def getQMRA_MonteCarloResultsThresholdQuantile(self,linkName:str,field:str, thresholdQuantile = 0.95)->float :
        quantile = np.quantile(self.SQMRAMC[linkName][field],thresholdQuantile)
        return quantile

    def setDistributionFunctions(self)->None:
        #sets distribution function dict:
        # Normal distribution (stats.norm)
        # Uniform distribution (stats.uniform)
        # Exponential distribution (stats.expon)
        # Gamma distribution (stats.gamma)
        # Beta distribution (stats.beta)
        # Poisson distribution (stats.poisson)
        # Binomial distribution (stats.binom)
        # Chi-squared distribution (stats.chi2)
        # Student's t-distribution (stats.t)
        # F-distribution (stats.f)
        self.distributionFunctionsD={'empirical':stats.ecdf, #caution this one is computed in a different way.
                                     'uniform':stats.uniform,
                                     'normal' :stats.norm,
                                     'exponential' :stats.expon,
                                     'gamma': stats.gamma,
                                     'beta':stats.beta}

    def getDistributionNames(self)->list:
        return list(self.distributionFunctionsD.keys())
    
    def fitDistributionFunctions(self)->None:
        if len(self.SData) == 0:
            return #no data

        #it loops over SData, distribution is fitted for each link
        for links in self.SData:
            C,_ = self.getLinkConcentration(linkName=links)
            #fit a distro:
            self.DistroFits[links]={}
            for name,distro in self.distributionFunctionsD.items():
                if not name == 'empirical':
                    #normal fit
                    nonNaNmask = np.logical_not(np.isnan(C))
                    if not nonNaNmask.any():
                        params = None
                        self.DistroFits[links][name] = {}
                        self.DistroFits[links][name]["params"] = params
                        self.DistroFits[links][name]['Kolmogorov-Smirnov test'] = {}
                        self.DistroFits[links][name]['Kolmogorov-Smirnov test']['test statistic'] = np.NaN
                        self.DistroFits[links][name]['Kolmogorov-Smirnov test']['test p-value'] = np.NaN
                        continue #skip code bellow
                    else:
                        npC = np.array(C)
                        try:
                            params = distro.fit(npC[nonNaNmask])
                            self.DistroFits[links][name] = {}
                            self.DistroFits[links][name]["params"] = params
                            #stats: Kolmogorov-Smirnov test
                            self.DistroFits[links][name]['Kolmogorov-Smirnov test'] = {}
                            ks_statistic, ks_p_value = stats.kstest(npC, distro.cdf, args=params)
                            self.DistroFits[links][name]['Kolmogorov-Smirnov test']['test statistic'] = ks_statistic
                            self.DistroFits[links][name]['Kolmogorov-Smirnov test']['test p-value'] = ks_p_value
                        except:
                            # simple fix
                            params = None
                            self.DistroFits[links][name] = {}
                            self.DistroFits[links][name]["params"] = params
                            self.DistroFits[links][name]['Kolmogorov-Smirnov test'] = {}
                            self.DistroFits[links][name]['Kolmogorov-Smirnov test']['test statistic'] = np.NaN
                            self.DistroFits[links][name]['Kolmogorov-Smirnov test']['test p-value'] = np.NaN
                            continue #skip code bellow


                else:
                    self.DistroFits[links][name] = {}
                    nonNaNmask = np.logical_not(np.isnan(C))
                    if not nonNaNmask.any():
                        self.DistroFits[links][name]['quantiles'] = np.array([np.nan,np.nan])
                        self.DistroFits[links][name]['probabilities']  = np.array([0.25,1])
                        self.DistroFits[links][name]['ecdf'] = None
                    else:
                        npC = np.array(C)
                        ecdf = distro(npC[nonNaNmask])
                        
                        self.DistroFits[links][name]['quantiles'] = ecdf.cdf.quantiles
                        self.DistroFits[links][name]['probabilities']  = ecdf.cdf.probabilities
                        self.DistroFits[links][name]['ecdf'] = ecdf
                    #stats: Kolmogorov-Smirnov test
                    self.DistroFits[links][name]['Kolmogorov-Smirnov test'] = {}
                    self.DistroFits[links][name]['Kolmogorov-Smirnov test']['test statistic'] = np.NaN
                    self.DistroFits[links][name]['Kolmogorov-Smirnov test']['test p-value'] = np.NaN



                # setting for link a best distribution:
                self.DistroSelections[links] = self.getBestDistributionName(links)

        return
    def calculateCDF(self,linkName:str,distributionName:str,vals:np.array)->np.array:
            #function probably the most usefull for plots
            distro = self.distributionFunctionsD[distributionName]
            if not distributionName == 'empirical':
                params = self.DistroFits[linkName][distributionName]["params"]
                if not params == None:
                    probabilities = distro.cdf(vals,*params)
                else:
                    probabilities = vals  * np.nan
                
            else: #empirical
                if not self.DistroFits[linkName][distributionName]['ecdf'] == None:
                    probabilities = self.DistroFits[linkName][distributionName]['ecdf'].cdf.evaluate(vals)
                else:
                    probabilities = vals  * np.nan
            return probabilities
    def getBestDistributionName(self,linkName:str)->str:
        bestName = 'empirical'
        #usink K-s test
        pvalue=0.0
        for distributionName in self.DistroFits[linkName]:

            if not distributionName == 'empirical':
                pvalue0 = self.DistroFits[linkName][distributionName]['Kolmogorov-Smirnov test']['test p-value'] 
                if not np.isnan(pvalue0) and pvalue0>pvalue:
                    pvalue=pvalue0
                    bestName = distributionName
        return bestName
    def getCurentDistributionName(self,linkName:str)->str:
        return self.DistroSelections[linkName]
    def setCurentDistributionName(self,linkName:str,selectedDistribution:str):
        if selectedDistribution in self.DistroFits[linkName].keys():
            self.DistroSelections[linkName] = selectedDistribution
        else:
            raise KeyError
        return


    def monteCarloSample(self,linkName:str,distributionName:str,N:int)->np.array:
        #function probably the most usefull for plots
        distro = self.distributionFunctionsD[distributionName]
        if not distributionName == 'empirical':
            params = self.DistroFits[linkName][distributionName]["params"]
            sample = distro.rvs(*params,N)
            
        else: #empirical
            subSample = np.random.uniform(0,1,N)
            p,q = self.getECDF(linkName)
            sample = np.interp(subSample,p,q)
        return sample
    
    def computeMCQMRA(self,nEvents :int,nYears : int)->None:
        # new version, with aditional sampling of:
        #log reduction measures
        # scalling factor
        #Qmra fields excluded: "Pinf"
        

        excludeQMRAFields = ["Pinf",'dosePerEvent']
        logReductionSample = self.makeLogReductionSampleFactor(nYears)
        scallingFactorSample = self.makePathogenScalingFactorSample(nYears)
        scallingFactorMean = self.pathogenScalingFactor
        
        # new feature 12Jun2024
        self.sConcentrationMCSampleReduced = {}
        for linkName in self.DistroFits:
            self.SQMRAMC[linkName] = {}
            self.makeConcentrationSamplesForLink(linkName,nEvents, nYears)

                #->updates self.sConcentrationMCSample[linkName]
            #now perform QMRA
            concentrationSample = self.sConcentrationMCSample[linkName] # each row - one mc year
            
            #12 jun2024, adding concentration sample to the structure
            self.sConcentrationMCSampleReduced[linkName] = np.empty_like( concentrationSample)
            self.sConcentrationMCSampleReduced[linkName][:] = self.sConcentrationMCSample[linkName]

            cRedCounter = -1

            firstRowFlag = True
            for c,lR,sF in zip(concentrationSample,logReductionSample,scallingFactorSample): # each row, one year
                # counter for the copy of reducitons in self.SQMRAMC[linkName]
                cRedCounter +=1

                # modifing log reducions
                self.updateSelectedLogReduction(lR)

                # concetntration factor will be applied directly in to formula:
                #q = self.qmra.calculateAll(scallingFactorMean*sF*c/1000) ##/ml not #/l
                #bug Jul24: 
                # removing scallingFactorMean
                q = self.qmra.calculateAll(sF*c/1000)

                # saving reduced concentrations
                self.sConcentrationMCSampleReduced[linkName][cRedCounter] = \
                    self.sConcentrationMCSampleReduced[linkName][cRedCounter]* 10**-np.sum(lR) *sF

                for fld in q:
                    if firstRowFlag:
                        self.SQMRAMC[linkName] [fld] = []
                    if not fld in excludeQMRAFields: #Pinf will be an array, so it is necesairy t0 exclude it
                        self.SQMRAMC[linkName] [fld].append(q[fld])
                firstRowFlag = False



        
        return
    
    def makeLogReductionSampleFactor(self,nYears:int) ->np.array:
        # returns a factor by which concentrations should be multiplied
        # not, distributions for concentrations were fitted for mean value, 
        # like meanVal here,
        # check for logReduction options:
        optList = self.qmra.getPreventiveMeasuresOptions()
        nOpt = len(optList)
        if nOpt==0:
            return np.zeros(nYears) # by def zeor values
        sample = np.random.uniform(0,1,size=(nYears,nOpt))
        # bands:

        logReductionsD = self.getPMOLogReductions()
        # loop over opts:
        for i,po in zip(range(nOpt),optList):
            val0 = logReductionsD[po][0]
            val1 = logReductionsD[po][1]
            minVal = min(val0,val1)
            maxVal = max(val0,val1)

            fWid = maxVal-minVal

            sample[:,i] = sample[:,i]*fWid+minVal
        
        return sample

    def makePathogenScalingFactorSample(self,nYears:int) ->np.array:
        # returns a factor by which concentrations should be multiplied
        # not, distributions for concentrations were fitted for mean value, 
        # like meanVal here,
        # check for logReduction options:
        
        minVal = min(self.pathogenScalingFactorsRanges)
        meanVal = sum(self.pathogenScalingFactorsRanges)/2
        maxVal = max(self.pathogenScalingFactorsRanges)
        #usnure, what for was /meanVal
        fLower = minVal#/meanVal
        fUpper = maxVal#/meanVal
        
        sample = np.random.uniform(fLower,fUpper,size=nYears)
        # bands:
        return sample





    def computeMCQMRA_obsolete(self,nEvents :int,nYears : int)->None:
        # to be removed, after finishng work on new version, that includes
        # other variables
        #Qmra fields excluded: "Pinf"
        
        excludeQMRAFields = ["Pinf",'dosePerEvent']
        


        for linkName in self.DistroFits:
            self.SQMRAMC[linkName] = {}
            self.makeConcentrationSamplesForLink(linkName,nEvents, nYears)

                #->updates self.sConcentrationMCSample[linkName]
            #now perform QMRA
            concentrationSample = self.sConcentrationMCSample[linkName] # each row - one mc year
            
            firstRowFlag = True
            for c in concentrationSample:
                q = self.qmra.calculateAll(c/1000) ##/ml not #/l
                for fld in q:
                    if firstRowFlag:
                        self.SQMRAMC[linkName] [fld] = []
                    if not fld in excludeQMRAFields: #Pinf will be an array, so it is necesairy ti exclude it
                        self.SQMRAMC[linkName] [fld].append(q[fld])
                firstRowFlag = False


        
        return



    def makeConcentrationSamplesForLink(self, linkName:str, nEvents:int ,nYears:int) ->None:
        #base value not multipied by scalling!
        #updates self.sConcentrationMCSample -Dict
        nMonteCarlo = nEvents*nYears
        #updates self.sConcentrationMCSample -Dict
        # for nMonteCarlo - returns real concentrations from events.
    
        # self.ConcentrationMCSample[linkName] 
        if nMonteCarlo ==0: #without sampling
            C,eventNames= self.getLinkConcentration(linkName)
            # 
            nTrueEvents = len(C)
            nTrueYears = int(np.ceil(nTrueEvents/nEvents)) #rounding up:
            indTrue = -1
            self.sConcentrationMCSample[linkName] = np.zeros((nTrueYears,nEvents))
            # number of observed events might me smaller that number of events in a year
            # data will be organizaed in a table nEvents X years. If trueEvents<nEvents, thatn nTrueEv=1
            # th missing events will be printed form true events - from the begining
            for irow in range(nTrueYears):
                for icol in  range(nEvents):
                    # write and update
                    indTrue+=1
                    if indTrue>len(C)-1:
                        indTrue=0 #starting coping from the beginning to fill missing data
                    self.sConcentrationMCSample[linkName][irow,icol]=C[indTrue]
        else:
            selectedDistributionName = self.getCurentDistributionName(linkName)
            C = self.monteCarloSample(linkName,selectedDistributionName,N=nMonteCarlo)
            self.sConcentrationMCSample[linkName]=np.reshape(C,(nYears,nEvents))
            # zeroing C<0:
            C[C<0] = 0.0

        return

    def getECDF(self,linkName:str)->tuple[np.array,np.array]:
            probabilities = self.DistroFits[linkName]['empirical']['probabilities']
            quantiles = self.DistroFits[linkName]['empirical']['quantiles']
            return probabilities,quantiles
    
    def getDistributionFormatedFitDescription(self,linkName:str,distributionName:str)->str:
        formatedString = ""
        if not distributionName == 'empircal':
            
            for flds in self.DistroFits[linkName][distributionName]:
                if not flds == 'params':
                    if not formatedString=="":
                        formatedString += "\n"
                    
                    formatedString+=flds
                    for strStats in self.DistroFits[linkName][distributionName][flds]:
                        tval = self.DistroFits[linkName][distributionName][flds][strStats]
                        formatedString+="\n"
                        formatedString+=f"{strStats} = {tval:.3g}"
        return formatedString
    

    def getThresholdValue(self,field:str)->float:
        if field in self.ThresholdValuesD:
            return self.ThresholdValuesD[field]
        else:
            return np.NaN

    def restoreDefaultPMO(self)-> None:
        for keys in self.PMOLogReductionsDefault:
            for i in range(self.PMOLogReductionsDefault[keys]):
                self.PMOLogReductions[keys][i]=self.PMOLogReductionsDefault[keys][i]
        pass

    def getPMOLogReductions(self)-> dict:
        return self.PMOLogReductions

    def setPMOLogReduction(self,key:str,index :int,val:float) -> None:
        #key pmo option
        #index: 0 for lower val, 1 for upper val
        # val - value:
        self.PMOLogReductions[key][index] = val
        pass
    def updateSelectedLogReduction(self,vals:np.array,popts:list |None = None) -> None:
        #overriding only log reduction!
        self.qmra.overrideSummaryLogReductionWithoutChangingDefaultVals(vals)