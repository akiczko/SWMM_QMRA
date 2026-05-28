#!/usr/bin/env python3
"""
qmra.py - Core Quantitative Microbial Risk Assessment (QMRA) calculation module.

This module implements the QMRA calculations for assessing microbial health risks
associated with stormwater reuse (e.g., garden irrigation, municipal irrigation,
toilet flushing) based on pathogen concentrations from SWMM simulations of
combined sewer overflows (CSOs).

The methodology follows the four-step QMRA framework (WHO, 2016; Australian
Guidelines for water recycling):
  1. Hazard identification (pathogen selection, e.g., Campylobacter, Rotavirus, Cryptosporidium)
  2. Hazard characterization (dose-response models: exponential or beta-Poisson)
  3. Exposure assessment (ingestion volumes and annual frequencies per activity)
  4. Risk characterization (Monte Carlo simulation for annual infection probability,
     probability of illness, and Disability-Adjusted Life Years - DALYs)

Key features:
- Supports log-reduction factors for preventive measures / treatment options
  (e.g., NBS, UV, PFA disinfection) with "best" and "worst" case values.
- Computes dose, probability of infection per event, annual infection risk,
  illness probability, and DALYs.
- Handles single-event or multi-event (annual series) concentration inputs,
  with optional random sampling of exposure events.
- Parameters loaded from JSON (log reductions, exposure routes, infection factors).

Authors:
  - Adam Kiczko (coding, methods) - adam_kiczko@sggw.edu.pl
  - Bartosz Szeląg (methods)

Developed in cooperation with:
  Department of Science and Engineering of Materials, Environment and Urban Planning – SIMAU,
  Polytechnic University of Marche.

Funding:
  This work was supported by the Horizon Europe WATERUN Project,
  “Innovative methodology to prevent and mitigate diffuse pollution from urban water runoff”,
  which has received funding from the European Union by the Horizon Europe program
  under grant agreement n° 101060922.

Reference:
  Szeląg, B., De Simoni, L., Kiczko, A., Sgroi, M., Eusebi, A.L., Fatone, F. (2025).
  Towards stormwater reuse risk management plans: Methodology and catchment scale
  evaluation of QMRA. Science of the Total Environment, 964, 178552.
  https://doi.org/10.1016/j.scitotenv.2025.178552

Version: 1.4 (polished for open-source release)
"""

from __future__ import annotations  # for -> None | float (unnecessary in Python >3.10)

import os
import json
import numpy as np


class qmra:
    """
    Quantitative Microbial Risk Assessment (QMRA) calculator.

    Implements probabilistic risk calculations linking SWMM-simulated pathogen
    concentrations in stormwater overflows to human health risks for defined
    reuse exposure scenarios.

    The class loads configurable parameters from a JSON file (see qmra.json):
    - logReductionOptions: preventive/treatment measures with log10 reduction values
    - routesOfExposureOptions: activities with ingestion volume (mL) and annual frequency
    - IFactors: dose-response parameters for selected pathogens (Rotavirus, Campylobacter, Cryptosporidium)

    Risk metrics computed:
    - Dose per exposure event (after log reductions)
    - Probability of infection per event (using exponential or beta-Poisson model)
    - Annual probability of infection (Pinf/year)
    - Annual probability of illness (P_illness/year)
    - Disability-Adjusted Life Years (DALYs/year)

    Typical usage (via GUI or script):
        q = qmra(mode="worst", preventiveOptions=["o16", "o15"],
                 exposureOptions=["o1"], infectionFactor="f2")
        results = q.calculateAll(concentrations_from_swmm)  # dict with DALYs, Pinf etc.
    """

    def __init__(self, parameterFile: str = "", mode: str = "worst",
                 preventiveOptions: list = None, exposureOptions: list = None,
                 infectionFactor: str = "f1",
                 pinfyearRepetitions: int = 0) -> None:
        """
        Initialize the QMRA calculator.

        Args:
            parameterFile: Path to JSON parameter file. If empty, uses 'qmra.json'
                           located next to this module.
            mode: Log-reduction selection mode - "worst" (conservative) or "best".
            preventiveOptions: List of keys for applied preventive/treatment measures,
                               e.g. ["o16", "o15"] for NBS + PFA (see listPreventiveMeasuresOptions).
            exposureOptions: List with single exposure route key, e.g. ["o1"] for Garden irrigation.
                             Only the first element is used (single route supported).
            infectionFactor: Pathogen key, e.g. "f2" for Campylobacter (see listInfectionFactors).
            pinfyearRepetitions: Number of Monte Carlo repetitions for annual infection
                                 probability when multi-event concentrations are provided.
                                 0 = deterministic sequential assignment (no shuffling).
                                 >0 enables random sampling of concentration events for exposures.
        """
        if preventiveOptions is None:
            preventiveOptions = []
        if exposureOptions is None:
            exposureOptions = ["o1", "o2"]

        # Parameter file: 'qmra.json' provides the template with all options.
        if parameterFile == "":
            # Default: parameters stored alongside the module
            mdirectory = os.path.dirname(__file__)
            parameterFile = os.path.join(mdirectory, "qmra.json")

        # Read the model parameters (user-provided or default):
        with open(parameterFile, "r") as fid:
            self.pStructure = json.load(fid)

        # Mode controls which log-reduction value ("best" or "worst") is used
        # from the preventive measures.
        self.mode = mode

        # Number of MC repetitions for Pinf/year calculation with multi-event data.
        # When >0, exposure concentrations are randomly drawn for each annual exposure.
        self.pinfyearRepetitions = pinfyearRepetitions

        # Apply user-selected preventive measures / treatments (log reductions)
        self.setPreventiveMeasuresOptions(preventiveOptions)

        # Apply exposure scenario (only one route supported)
        self.setExposureOptions(exposureOptions)

        # Select pathogen / infection dose-response model
        self.setInfectionFactor(infectionFactor)

    def printParameters(self) -> None:
        """Print a formatted summary of all loaded QMRA parameters to stdout."""
        # Preventive measures / log reductions
        self.header("Preventive measures")
        for key, flds in self.pStructure["logReductionOptions"].items():
            name = flds["name"]
            bestValue = flds["best"]
            worstValue = flds["worst"]
            print(f"[{key}]: {name}:")
            print(f"\tWorst: {worstValue}")
            print(f"\tBest: {bestValue}")

        # Routes of exposure
        self.header("Routes of exposure")
        for key, flds in self.pStructure["routesOfExposureOptions"].items():
            name = flds["name"]
            ExposureDose = flds["ExposureDose"]
            Frequency = flds["Frequency"]
            print(f"[{key}]: {name}:")
            print(f"\tVolume (mL) = Exposure dose per event = {ExposureDose}")
            print(f"\tFrequency/ person/year = N° event per year = {Frequency}")

        # Infection Factors (pathogens)
        self.header("Infection Factors")
        for key, flds in self.pStructure["IFactors"].items():
            name = flds["name"]
            alpha = flds["alpha"]
            beta = flds["beta"]
            DoseResponseConstant = flds["DoseResponseConstant"]
            RatioIllness = flds["RatioIllness"] #fPill
            DALY = flds["DALY"] #DALYs
            SusceptibilityFraction = flds["SusceptibilityFraction"]

            print(f"[{key}]: {name}:")
            print(f"\tAlpha = {alpha}")
            print(f"\tBeta = {beta}")
            print(f"\tDose-response constants = {DoseResponseConstant}")
            print(f"\tRatioIllness = {RatioIllness}")
            print(f"\tDALY = {DALY}")
            print(f"\tSusceptibility Fraction = {SusceptibilityFraction}")

    def listPreventiveMeasuresOptions(self, printList: bool = False) -> dict:
        """
        List available preventive / treatment measures (log-reduction options).

        Args:
            printList: If True, also print a formatted table to stdout.

        Returns:
            Dictionary {option_key: name, ...} for all configured measures.
        """
        preventiveMeasuresOptionsList = {}
        if printList:
            self.header("Preventive measures")
        for key, flds in self.pStructure["logReductionOptions"].items():
            name = flds["name"]
            preventiveMeasuresOptionsList[key] = name
            if printList:
                bestValue = flds["best"]
                worstValue = flds["worst"]
                print(f"[{key}]: {name}:")
                print(f"\tWorst: {worstValue}")
                print(f"\tBest: {bestValue}")

        return preventiveMeasuresOptionsList

    def listLogReductions(self) -> dict:
        """
        Return the log-reduction values (worst, best) for all preventive options.

        Returns:
            dict: {option_key: [worst_value, best_value], ...}
        """
        preventiveLogReductions = {}
        for key, flds in self.pStructure["logReductionOptions"].items():
            preventiveLogReductions[key] = [flds["worst"], flds["best"]]

        return preventiveLogReductions

    def changeDefaultLogReductions(self, pmo: str | dict, logReductionNewValue=None):
        """
        Modify the log-reduction value for one or more preventive options.

        Changes affect the value used in subsequent calculations according to
        the current self.mode ("worst" or "best").

        Args:
            pmo: Either a single option key (str) or a dict of {key: new_value}.
            logReductionNewValue: When pmo is str, the new numeric value.
                                  When pmo is dict, pass None.

        Examples:
            changeDefaultLogReductions('o16', 1.5)           # single
            changeDefaultLogReductions({'o15': 3.0, 'o17': 4.5})
        """
        mode = self.mode
        if isinstance(pmo, str) and logReductionNewValue is not None:
            self.pStructure["logReductionOptions"][pmo][mode] = logReductionNewValue
        elif isinstance(pmo, dict) and logReductionNewValue is None:
            for po in pmo:
                self.pStructure["logReductionOptions"][po][mode] = pmo[po]
        else:
            raise TypeError("Invalid arguments: use str+value or dict of updates")

    def overrideSummaryLogReductionWithoutChangingDefaultVals(self, vals: np.array):
        """
        Directly set the aggregated log reduction used in calculations.

        This bypasses the normal summation from selected preventiveOptions
        and does not alter stored default values in pStructure.
        """
        self.logReduction = 0.0
        if vals.size > 1:
            self.logReduction += float(sum(vals))
        else:
            self.logReduction = float(vals)


    def setPreventiveMeasuresOptions(self, preventiveOptions: list) -> None:
        """
        Configure the preventive/treatment measures to be applied.

        The total log10 reduction is summed from the selected options using the
        value corresponding to the current mode ("worst" or "best").

        Args:
            preventiveOptions: List of option keys, e.g. ["o14", "o16"].
        """
        self.logReduction = 0.0
        mode = self.mode
        for key in preventiveOptions:
            self.logReduction += self.pStructure["logReductionOptions"][key][mode]

        # Store selected options for later reference / reporting
        self.preventingOptions = preventiveOptions

    def getPreventiveMeasuresOptions(self) -> list:
        """Return the currently selected preventive measure option keys."""
        return self.preventingOptions

    def listExposureOptions(self, printList: bool = False) -> dict:
        """
        List available exposure routes / reuse scenarios.

        Args:
            printList: If True, print a formatted summary to stdout.

        Returns:
            dict: {option_key: descriptive_name, ...}
        """
        exposureOptions = {}
        if printList:
            self.header("Routes of exposure")
        for key, flds in self.pStructure["routesOfExposureOptions"].items():
            name = flds["name"]
            exposureOptions[key] = name
            if printList:
                ExposureDose = flds["ExposureDose"]
                Frequency = flds["Frequency"]
                print(f"[{key}]: {name}:")
                print(f"\tVolume (mL) = Exposure dose per event = {ExposureDose}")
                print(f"\tFrequency/ person/year = N° event per year = {Frequency}")

        return exposureOptions

    def setExposureOption(self, exposureOption: str) -> None:
        """
        Set a single exposure route (reuse activity).

        Args:
            exposureOption: Key such as "o1" (Garden irrigation), "o2", "o3".
        """
        self.exposureOption = exposureOption
        self.exposureDosePerEvent = self.pStructure[
            "routesOfExposureOptions"][exposureOption]["ExposureDose"]
        self.frequencyPersonYear = self.pStructure[
            "routesOfExposureOptions"][exposureOption]["Frequency"]

    def setExposureOptions(self, exposureOptions: list) -> None:
        """
        Compatibility wrapper. Only the first exposure option is used.

        The QMRA engine currently supports a single exposure route per run.
        """
        self.setExposureOption(exposureOptions[0])
        if len(exposureOptions) > 1:
            print("Warning: Only the first exposure option is used (single route supported).")


    def listInfectionFactors(self, printList: bool = False) -> dict:
        """
        List available pathogen / infection factor models.

        Args:
            printList: If True, also print detailed parameters to stdout.

        Returns:
            dict: {factor_key: pathogen_name, ...}
        """
        infectionFactors = {}
        if printList:
            self.header("Infection Factors")
        for key, flds in self.pStructure["IFactors"].items():
            name = flds["name"]
            infectionFactors[key] = name
            if printList:
                alpha = flds["alpha"]
                beta = flds["beta"]
                RatioIllness = flds["RatioIllness"]
                DALY = flds["DALY"]
                SusceptibilityFraction = flds["SusceptibilityFraction"]

                print(f"[{key}]: {name}:")
                print(f"\tAlpha = {alpha}")
                print(f"\tBeta = {beta}")
                print(f"\tRatioIllness = {RatioIllness}")
                print(f"\tDALY = {DALY}")
                print(f"\tSusceptibility Fraction = {SusceptibilityFraction}")
        return infectionFactors

    def setInfectionFactor(self, infectionFactor: str) -> None:
        """
        Select the pathogen (infection factor) and configure the dose-response model.

        Supported models (per JSON definition):
            - "exponential"  -> probabilityOfInfectionExponentialModel
            - "beta-poisson" -> probabilityOfInfectionBetaPoissonModel

        Args:
            infectionFactor: Key e.g. "f1" (Rotavirus), "f2" (Campylobacter), "f3" (Cryptosporidium).
        """
        self.infectionFactor = infectionFactor

        # Cache DALY and susceptibility parameters used in final risk metrics
        self.infectionFactor_DALY = self.pStructure[
            "IFactors"][infectionFactor]["DALY"]
        self.infectionFactor_susceptibilityFraction = self.pStructure[
            "IFactors"][infectionFactor]["SusceptibilityFraction"]

        # Bind the appropriate dose-response function
        modelName = self.pStructure["IFactors"][infectionFactor]["model"]
        if modelName == "exponential":
            self.probabilityOfInfectionModel = self.probabilityOfInfectionExponentialModel
        elif modelName == "beta-poisson":
            self.probabilityOfInfectionModel = self.probabilityOfInfectionBetaPoissonModel
        else:
            raise Exception(
                f'Unsupported model in qmra.json: {modelName}. '
                'Must be "exponential" or "beta-poisson".'
            )

    def probabilityOfInfectionBetaPoissonModel(self, dose: float | np.array) -> float | np.array:
        """
        Beta-Poisson dose-response model (used for Cryptosporidium).

        P_inf = 1 - exp(-r * dose)
        """
        infectionFactor = self.infectionFactor
        r = self.pStructure["IFactors"][infectionFactor]["DoseResponseConstant"]
        Pinf = (1 - np.exp(-r * dose))
        return Pinf

    def probabilityOfInfectionExponentialModel(self, dose: float | np.array) -> float | np.array:
        """
        Exponential (Beta-Poisson approximation) dose-response model.

        P_inf = 1 - (1 + dose / beta) ^ (-alpha)
        Used for Rotavirus and Campylobacter.
        """
        infectionFactor = self.infectionFactor
        beta = self.pStructure["IFactors"][infectionFactor]["beta"]
        alpha = self.pStructure["IFactors"][infectionFactor]["alpha"]
        Pinf = (1 - (1 + dose / beta) ** -alpha)
        return Pinf


    # def calculateDoseResponse(self,sourceConcentration: float | np.array) ->list:
    #     # list because there might be several routes of exposure
    #     dosePerEvent = []
    #     for eXD in self.exposureDosePerEvent:
    #         dosePerEvent.append(sourceConcentration * 10**-self.logReduction*eXD)

    #     return dosePerEvent #if type same as sourceConcentration
    
    def calculateDoseResponse(self, sourceConcentration: float | np.array) -> float | np.array:
        """
        Compute the pathogen dose per exposure event.

        Applies the aggregated log reduction from selected preventive measures
        and the ingestion volume of the chosen exposure route.

        Args:
            sourceConcentration: Pathogen concentration (organisms / mL) -
                                 scalar or array (e.g., one value per SWMM event).

        Returns:
            Dose per event (organisms) in the same shape as input.
        """
        # sourceConcentration unit: organisms / mL
        eXD = self.exposureDosePerEvent  # mL per event
        dosePerEvent = sourceConcentration * (10 ** -self.logReduction) * eXD
        return dosePerEvent

    # def calculateProbabilityOfInfection(self,dosePerEvent:list)->list:
    #     # length of the output depends on the number of exposure routes
    #     # beta = self.infectionFactor_beta
    #     # alpha = self.infectionFactor_alpha

    #     # Pinf has to be calculated for all exposure routes
    #     Pinf = []
    #     for dPE in dosePerEvent:
    #         pinf = self.probabilityOfInfectionModel(dPE)
    #         Pinf.append(pinf) # in sourece xlsx it was (1 - (1+dPE/beta)**-alpha)
        
    #     return Pinf # list of a length same as number of exposure Factors
    
    def calculateProbabilityOfInfection(self, dosePerEvent: float | np.array) -> float | np.array:
        """
        Calculate probability of infection for a single exposure event.

        Delegates to the model selected in setInfectionFactor (exponential or beta-Poisson).

        Args:
            dosePerEvent: Ingested dose (organisms) per exposure event.

        Returns:
            Probability of infection (0-1) in same shape as input.
        """
        Pinf = self.probabilityOfInfectionModel(dosePerEvent)
        return Pinf

    # def calculateProbabilityOfInfectionInOneYear(self, Pinf:list)->float | np.array | np.ndarray:
    #     # Pinf is computed for each route of exposure
    #     # function return combined Pinf

    #     # the output type depends on the type of the input data: float or np.array:
    #     if type (Pinf[0]) is float: #single concentration simulation:
    #         PNotInf = 1 #temporary value
    #     else: 
    #         PNotInf = np.ones(Pinf[0].shape) #temporary value
    

    #     # loop to compute probability of not getting infected:
    #     for pinfi, Ni in zip(Pinf,self.frequencyPersonYear):
    #         PNotInf *=  (1-pinfi)**Ni
        
    #     # computing TOTAL PROBABILITY OF INFECTION IN ONE YEAR
    #     # type same as PNotInf
    #     PinfCombined = 1- PNotInf

        
    #     return PinfCombined # type as dosePerEvent
    
    def calculateProbabilityOfInfectionInOneYear(self, Pinf: float | np.array) -> float:
        """
        Compute the annual probability of infection (P_inf/year) per person.

        For a single concentration value: uses the exact formula
            P_inf_year = 1 - (1 - P_inf_event) ^ N
        where N = annual exposure frequency for the selected route.

        For an array of concentrations (e.g. one per SWMM overflow event):
            - If pinfyearRepetitions == 0: deterministic round-robin assignment
              of concentration events to the N annual exposures.
            - If pinfyearRepetitions > 0: Monte Carlo averaging over random
              sampling of concentration events for each of the N exposures.

        Args:
            Pinf: Probability of infection per single exposure event
                  (scalar or 1-D array of event concentrations).

        Returns:
            Annual probability of infection (pppy - per person per year).
        """
        PNotInf = 1.0
        if isinstance(Pinf, (float, np.float64)):
            # Single concentration (or average) case
            PNotInf *= (1 - Pinf) ** self.frequencyPersonYear
        else:
            # Multi-event concentrations provided (one value per SWMM event)
            N = self.frequencyPersonYear  # number of exposures per year
            nConcentrationEvents = len(Pinf)
            if self.pinfyearRepetitions > 0:
                # Monte Carlo: average over random draws
                PNotInf = 0.0
                for _ in range(self.pinfyearRepetitions):
                    PNotInf0 = 1.0
                    for _n in range(N):
                        randomPinf = np.random.choice(Pinf)
                        PNotInf0 *= (1 - randomPinf)
                    PNotInf += PNotInf0 / self.pinfyearRepetitions
            else:
                # Deterministic sequential cycling through available events
                i = 0
                for _n in range(N):
                    if i == nConcentrationEvents:
                        i = 0
                    PNotInf *= (1 - Pinf[i])
                    i += 1

        # Final annual infection probability
        PinfCombined = 1 - PNotInf
        return PinfCombined
    def calculateProbabilityOfIllness(self, PinfCombined: float | np.array | np.ndarray) -> float | np.array | np.ndarray:
        """
        Convert annual infection probability to annual illness probability.

        Uses the pathogen-specific RatioIllness (illness/infection) from parameters.
        """
        infectionFactor = self.infectionFactor
        ratio = self.pStructure["IFactors"][infectionFactor]["RatioIllness"]
        PIllnessYear = PinfCombined * ratio
        return PIllnessYear

    def calculateDALYs(self, PIllnessYear: float | np.array | np.ndarray) -> float | np.array | np.ndarray:
        """
        Compute Disability-Adjusted Life Years (DALYs) per year.

        DALYs = P_illness/year * DALY_per_case * susceptibility_fraction
        """
        daly = self.infectionFactor_DALY
        susceptibilityFraction = self.infectionFactor_susceptibilityFraction
        DALYs = PIllnessYear * daly * susceptibilityFraction
        return DALYs

    def calculateAll(self, sourceConcentration: float | np.array | np.ndarray) -> dict:
        """
        Convenience wrapper: run the full QMRA pipeline for given concentration(s).

        Returns a dictionary with all intermediate and final risk metrics:
            - DALYs
            - dosePerEvent
            - Pinf (per-event infection prob.)
            - PinfCombined (annual)
            - PIllnessYear (annual)
        """
        dosePerEvent = self.calculateDoseResponse(sourceConcentration)
        Pinf = self.calculateProbabilityOfInfection(dosePerEvent)
        PinfCombined = self.calculateProbabilityOfInfectionInOneYear(Pinf)
        PIllnessYear = self.calculateProbabilityOfIllness(PinfCombined)
        DALYs = self.calculateDALYs(PIllnessYear)

        return {
            "DALYs": DALYs,
            "dosePerEvent": dosePerEvent,
            "Pinf": Pinf,
            "PinfCombined": PinfCombined,
            "PIllnessYear": PIllnessYear
        }

    def calculateAllMultiEvent(self, sourceConcentration: float | np.array | np.ndarray) -> dict:
        """
        Legacy multi-event wrapper (kept for backward compatibility).

        Note: internally calls calculateAll logic; the [0] indexing on Pinf
        was present in the original implementation.
        """
        dosePerEvent = self.calculateDoseResponse(sourceConcentration)
        Pinf = self.calculateProbabilityOfInfection(dosePerEvent)[0]
        PinfCombined = self.calculateProbabilityOfInfectionInOneYear(Pinf)
        PIllnessYear = self.calculateProbabilityOfIllness(PinfCombined)
        DALYs = self.calculateDALYs(PIllnessYear)

        return {
            "DALYs": DALYs,
            "dosePerEvent": dosePerEvent,
            "Pinf": Pinf,
            "PinfCombined": PinfCombined,
            "PIllnessYear": PIllnessYear
        }

    def header(self, s: str) -> None:
        """Utility: print a section header for console output."""
        print(80 * "=" + "\n" + s + "\n" + 80 * "=")


