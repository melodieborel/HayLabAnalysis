# # Associate Ca2+ signal with sleep stages for each session & subsessions using crossregistration

#######################################################################################
                            # Define Experiment type #
#######################################################################################

DrugExperiment = 0 # = 1 if CGP Experiment // DrugExperiment=0 if Baseline Experiment

AnalysisID = '' 

local = False

if local:
    dir = "//10.69.168.1/crnldata/forgetting/Aurelie/MiniscopeOE_data/L1NDNF_mice/"
else: 
    dir = "/mnt/data/TheaM_other/Goodmice/"

mapp = {1: 'AW',  2: 'QW', 3: 'NREM',  4: 'IS', 5: 'REM',  6: 'undefined'}
SWR_FILES = [("SWRCA1_MLdetection.csv", "SWR", "CA1"),
             ("SWRRSC_MLdetection.csv", "SWR", "RSC")]
UDS_FILES = [("UDSS1_MLdetection.csv",  "UDS", "S1"),
             ("UDSPFC_MLdetection.csv", "UDS", "PFC"),
             ("UDSRSC_MLdetection.csv", "UDS", "RSC")]
drugs = ['baseline']
EXCLUDED_DATES = {'NV': ['2026_02_16']}   # dates à ignorer, par souris (le comptage des jours commence après)

permuted = 0 # 0 if not permuted / 1 if permuted

CTX=['S1', 'PFC', 'RSC']
CTX2=['CA1', 'RSC']

Coupling=['', 'UnCoupled', 'PreCoupled', 'PostCoupled', 'PrePostCoupled']

before = 500 # Max distance in ms between a SWR and a spindle to be considered as Precoupled
after = 1000 # Max distance in ms between a spindle and a SWR to be considered as Postcoupled
durationUDS  = 1 # number of sec before and after the UDS onset taken into acount
durationSWR = 1 # number of sec before and after the SWR onset taken into acount


#######################################################################################
                                # Load packages #
#######################################################################################

import os
import math
import numpy as np
from scipy import signal
import json
from pathlib import Path
import xarray as xr
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider, Button, Cursor
import pickle
import sys 
from datetime import datetime
from ast import literal_eval
from scipy.signal import find_peaks
from scipy.stats import zscore
from scipy import stats
from itertools import groupby
from IPython.display import display
from scipy.interpolate import griddata
import numpy as np
from scipy.signal import butter, filtfilt, hilbert
import matplotlib.pyplot as plt
from scipy import interpolate
import numpy.matlib
from sklearn.decomposition import PCA
from scipy import stats
import numpy as np
import pickle
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import resample
from scipy.signal import resample_poly
from math import gcd
import warnings
import numpy as np
from scipy.stats import zscore
import random
import time
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
from collections import Counter, defaultdict

warnings.filterwarnings("ignore")
import sys
class Tee:
    def __init__(self, *files):
        self.files = files
    def write(self, obj):
        for f in self.files:
            f.write(obj)
            f.flush()
    def flush(self):
        for f in self.files:
            f.flush()

if local: 
    os.chdir("C:/Users/Manip2/SCRIPTS/minian/")
else: 
    sys.path.append("/home/thea.michel/minian/")

minian_path = os.path.join(os.path.abspath('..'),'minian')
print("The folder used for minian procedures is : {}".format(minian_path))
sys.path.append(minian_path)

from minian.utilities import (
    TaskAnnotation,
    get_optimal_chk,
    load_videos,
    open_minian,
    save_minian,
)
#######################################################################################
                                # Define functions #
#######################################################################################

def is_between(myList, starttime, endtime):
    IsTrue=False
    for ind in range(len(myList)):
        if starttime <= myList[ind] <= endtime:
            IsTrue=True
    return IsTrue

def resample_matrix(data, orig_rate, target_rate, axis=0):
    if orig_rate == target_rate:
        return data.copy()
    # Compute integer up/down factors using GCD
    up = int(target_rate)
    down = int(orig_rate)
    factor = gcd(up, down)
    up //= factor
    down //= factor
    return resample_poly(data, up=up, down=down, axis=axis)

def bin_sum_fractional(x, Fs1, Fs2):
    N = len(x)
    bin_width = Fs1 / Fs2
    y = []
    start = 0
    while start < N:
        end = start + bin_width
        i_start = int(np.floor(start))
        i_end = int(np.floor(end))
        if i_end >= N:
            i_end = N - 1
        total = 0.0
        total += x[i_start] * (1 - (start - i_start))
        for i in range(i_start + 1, i_end):
            total += x[i]
        if i_end > i_start:
            total += x[i_end] * (end - i_end)
        y.append(total)
        start = end
    return np.array(y)

def add_closest(df):   # modification : remplace la colonne DistanceClosest... qui existait dans les anciens fichiers
    """Distance (ms) entre le début de chaque événement et le début de l'événement le plus proche d'une AUTRE région."""
    df = df.copy()
    df['DistanceClosest'] = np.nan
    for ctx in df['CTX'].unique():
        others = np.sort(df.loc[df['CTX'] != ctx, 'start time'].values)
        if len(others) == 0:
            continue
        m = df['CTX'] == ctx
        s = df.loc[m, 'start time'].values
        idx = np.searchsorted(others, s)
        left = others[np.clip(idx - 1, 0, len(others) - 1)]
        right = others[np.clip(idx, 0, len(others) - 1)]
        df.loc[m, 'DistanceClosest'] = np.where(np.abs(left - s) <= np.abs(right - s), left - s, right - s)
    return df

def load_osc(oe, files):   # modification : remplace la lecture de SWRCA1&RSC_finedetection.csv / SpindlesS1&PFC_finedetection.csv
    """Lit les fichiers *_MLdetection.csv de l'auto-processing, un par région, et les empile dans une seule liste triée."""
    dfs = []
    for fname, osc, region in files:
        f = oe / fname
        if not f.exists():
            print(f"   fichier manquant : {f}")
            continue
        df = pd.read_csv(f, index_col=0)
        if len(df) == 0:
            continue
        if 'toKeep' in df.columns:
            df = df[df['toKeep'].astype(str).isin(['True', 'VRAI'])]
        df = df.copy()
        df['CTX'] = region            # région de détection (remplace l'ancienne colonne CTX)
        df['StartingLoc'] = region
        df['LocalGlobal'] = 'Local'   # pas de détection globale pour l'instant
        dfs.append(df)
    if len(dfs) == 0:
        return pd.DataFrame(columns=['start time', 'end time', 'CTX', 'LocalGlobal', 'StartingLoc', 'DistanceClosest'])
    out = pd.concat(dfs, ignore_index=True).sort_values('start time').reset_index(drop=True)
    return add_closest(out)

def osc_extra(row):   # modification : propriétés des événements issues de l'auto-processing
    vs = pd.to_numeric(row.get('VigilanceState', np.nan), errors='coerce')
    return {'Substate': mapp.get(int(vs)) if not pd.isna(vs) else None,
            'Region': row['CTX'],
            'Osc_Start_ms': row['start time'], 'Osc_End_ms': row['end time'],
            'Osc_Duration_ms': row.get('duration (ms)', np.nan),
            'Osc_Amplitude_uV': row.get('amplitude (uV)', np.nan),
            'Osc_Frequency_Hz': row.get('frequency (Hz)', np.nan),
            'Osc_Quality': row.get('quality_score', np.nan),
            'Osc_Confidence': row.get('confidence', np.nan),
            'Overlapping_Baseline': row.get('Overlapping_Baseline', np.nan)}

#######################################################################################
                # Load sleep score and Ca2+ time series numpy arrays #
#######################################################################################

all_expe_types=['baseline','preCGP', 'postCGP'] if DrugExperiment else ['baseline', 'preCGP']

# Get the current date and time
FolderNameSave=str(datetime.now())[:19]
FolderNameSave = FolderNameSave.replace(" ", "_").replace(".", "_").replace(":", "_")

destination_folder= f"/crnldata/forgetting/Théa/MiniscopeOE_analysis/Allocentrick_task/5_OscActivity_{FolderNameSave}{AnalysisID}"
os.makedirs(destination_folder)
folder_to_save=Path(destination_folder)

logfile = open(f"{destination_folder}/output_log.txt", 'w')
sys.stdout = Tee(sys.stdout, logfile)  # print goes to both


#for dpath in Path(dir).glob('**/Exploration_task/mappingsAB.pkl'):
def process_file(dpath):

    data = {}        
    counter=0
    counter2=0

    norm_freq=20 # final miniscope frequency used for all recordings


    UDS_GlobalResults= pd.DataFrame(data, columns=['Mice', 'NeuronType','Session','Session_Date', 'Session_Time', 'Day', 'Trial', 'Unique_Unit','UnitNumber','UnitValue','Unit_ID', 'UnitLocation','ExpeType',
                                                            'UDSStatut','UDSStartLocation','GlobalUDS', 'SWRLoc', 'UDSNumber','UDSDuration','SWR_inside_UDS','DistanceSWR_UDS','DistanceClosestUDS',
                                                            'Region', 'Substate', 'Osc_Start_ms', 'Osc_End_ms', 'Osc_Duration_ms', 'Osc_Amplitude_uV', 'Osc_Frequency_Hz', 'Osc_Quality', 'Osc_Confidence', 'Overlapping_Baseline',
                                                            'AUC_1stQuarter','AUC_2ndQuarter','AUC_3rdQuarter','AUC_4thQuarter','AUC_1stHalf','AUC_2ndHalf',
                                                            'FR_1stQuarter','FR_2ndQuarter','FR_3rdQuarter','FR_4thQuarter','FR_1stHalf','FR_2ndHalf'])   
    SWR_GlobalResults= pd.DataFrame(data, columns=['Mice', 'NeuronType','Session','Session_Date','Session_Time', 'Day', 'Trial', 'Unique_Unit','UnitNumber','UnitValue','Unit_ID','UnitLocation','ExpeType',
                                                'SWRStatut','SWRStartLocation','GlobalSWR', 'UDSLoc', 'SWRNumber','SWRDuration', 'SWR_inside_UDS','DistanceSWR_UDS','DistanceClosestSWR',
                                                'Region', 'Substate', 'Osc_Start_ms', 'Osc_End_ms', 'Osc_Duration_ms', 'Osc_Amplitude_uV', 'Osc_Frequency_Hz', 'Osc_Quality', 'Osc_Confidence', 'Overlapping_Baseline',
                                                'AUC_1stQuarter','AUC_2ndQuarter','AUC_3rdQuarter','AUC_4thQuarter','AUC_1stHalf','AUC_2ndHalf',
                                                'FR_1stQuarter','FR_2ndQuarter','FR_3rdQuarter','FR_4thQuarter','FR_1stHalf','FR_2ndHalf'])

    for drug in drugs: 
        for coup in Coupling:            
            for ctx in CTX:            
                locals()[f'dict_All_ActivityCa_{coup}UDS{ctx}_{drug}']={}
            for ctx2 in CTX2:       
                locals()[f'dict_All_ActivityCa_{coup}SWR{ctx2}_{drug}']={}     


    mappfile = open(dpath.parents[0]/ f'mappings_Oct10_edited.pkl', 'rb')
    mapping = pickle.load(mappfile)
    mapping_sess = mapping['session']   

    centroidfile = open(dpath.parents[0]/ f'cents_Oct10.pkl', 'rb')
    centroids = pickle.load(centroidfile)
    centroids_sess = centroids['session']   

    mice = dpath.parents[1].parts[-1]
    NeuronType = 'L1NDNF_mice' #dpath.parents[2].parts[-1]

    nb_minian_total=0
    dict_Calcium = {}
    dict_Deconv = {}
    dict_Stamps = {}
    dict_TodropFile = {}
    dict_StampsMiniscope = {}
    dict_SWRprop = {}
    dict_UDSprop= {}

    previousEndTime=0
    InitialStartTime=0

    minian_folders = [f for f in dpath.parents[0].rglob('minian') if f.is_dir()]

    minian_folders = sorted(
        minian_folders,
        key=lambda p: (
            p.parents[4].name if any(p.parents[1].glob('*V4_Miniscope/timeStamps.csv')) else p.parents[5].name,
            p.parents[1].name if any(p.parents[1].glob('*V4_Miniscope/timeStamps.csv')) else p.parents[0].name
        )
    )

    day=1                           # modification : compteurs Day / Trial
    trial=1
    previousmice = None
    previous_session_date = None
    previous_session_type = None

    
    for minianpath in minian_folders: # for each minian folders found in this mouse 

        # modification : garder uniquement Training (comme le script des états de vigilance)
        if "training" not in [p.lower() for p in minianpath.parts]:
            continue

        drug= 'baseline'

        if 1==1: # any(p in all_expe_types for p in minianpath.parts): # have to be to the expe_types

            cPreCoupled=0
            cPostCoupled=0
            cPrePostCoupled=0
            cUnCoupled=0
            cGlobal=0
            cLocalS1=0
            cLocalPFC=0
            cLocalRSCuds=0 
            cGlobalSWR=0
            cLocalCA1=0
            cLocalRSC=0

            cPreCoupledSWR=0
            cPostCoupledSWR=0
            cPrePostCoupledSWR=0
            cUnCoupledSWR=0   
            
            if any(minianpath.parents[1].glob('*V4_Miniscope/timeStamps.csv')): 
                session_path=minianpath.parents[1]        
                tsmini= pd.read_csv(list(session_path.glob('*V4_Miniscope/timeStamps.csv'))[0])['Time Stamp (ms)']
                V4subfolder=False               
                if any(session_path.parent.rglob('OpenEphys/EphyViewer_ManualScor5s_6Stages.csv')):
                    session_type=minianpath.parents[3].name
                    session_date=minianpath.parents[4].name
                    session_time=minianpath.parents[1].name
                else:
                    session_type=minianpath.parents[2].name
                    session_date=minianpath.parents[3].name
                    session_time=minianpath.parents[1].name
                session=session_time        
            elif any(minianpath.parents[2].glob('*V4_Miniscope/timeStamps.csv')):
                session_path=minianpath.parents[2]      
                tsmini= pd.read_csv(list(session_path.glob('*V4_Miniscope/timeStamps.csv'))[0])['Time Stamp (ms)']                      
                V4subfolder=True
                session_type=minianpath.parents[4].name
                session_date=minianpath.parents[5].name
                session_time=minianpath.parents[0].name
            else:                  
                continue
            session = session_date + '_' + session_time  
            if session_date in EXCLUDED_DATES.get(mice, []):   # modification : date exclue, ne compte pas comme un jour
                print(f"Date exclue : {mice} {session_date} ({session_type}, {session_time})")
                continue
            if mice == previousmice:  
                if session_date == previous_session_date:
                    if session_type == previous_session_type:
                        trial += 1
                    else:
                        trial = 1
                else:
                    day += 1
                    trial = 1
            else:
                day, trial = 1, 1
            previousmice, previous_session_date, previous_session_type = mice, session_date, session_type


            if session_type == 'SleepAfter':

                print(f"Processing {session_type} session of {mice}: {session} on the {session_date}, subfolders = {V4subfolder}")

                minian_ds = open_minian(minianpath)
                dict_Calcium[session] = minian_ds['C'] # calcium traces 
                dict_Deconv[session] = minian_ds['S'] # estimated spikes deconvolved activity
                
                try: 
                    try: 
                        with open(minianpath.parent / f'TodropFileAB.json', 'r') as f:
                            unit_to_drop = json.load(f)
                            dict_TodropFile[session]  = unit_to_drop
                    except: 
                        with open(minianpath/ f'TodropFileAB.json', 'r') as f:
                            unit_to_drop = json.load(f)
                            dict_TodropFile[session]  = unit_to_drop
                    nb_minian_total+=1
                except:
                    continue


                oe_folder = session_path.parent / 'OpenEphys'
                dict_SWRprop[session] = load_osc(oe_folder, SWR_FILES)
                dict_UDSprop[session] = load_osc(oe_folder, UDS_FILES)


                # Start time & freq miniscope
                
                dict_StampsMiniscope[session]  = pd.read_csv(list(session_path.glob('*V4_Miniscope/timeStamps.csv'))[0])

                freqLFP=1000    
                numbdropfr= 0         
                
                nb_minian_total+=1

                #######################################################################################
                # Distribute Ca2+ intensity & spikes to vigilance states for each sessions #
                #######################################################################################
                    
                # Adjust the StartTime if subsessions

                dict_Stamps[session]  = pd.read_excel(session_path/ f'SynchroFile.xlsx')     
                StartTime = list(dict_Stamps[session][0])[0] 
                if math.isnan(StartTime):   # modification : comme dans le script des états de vigilance
                    StartTime = 0 # No OpenEphys file found, so Miniscope start relative to OpenEphys start equal 0
                StartTimeO = StartTime
                minian_freq=list(dict_Stamps[session][0])[2] # in Hz
                TimeStamps_miniscope=dict_StampsMiniscope[session]
                TimeStamps_miniscope["Time Stamp (ms)"]=TimeStamps_miniscope["Time Stamp (ms)"] + (StartTimeO*1000)

                if InitialStartTime==0:
                    InitialStartTime=StartTime    
                    firstframe=0
                    StartTimeMiniscope=0 # start time of miniscope rec of that subsesssions relative to the start of the mniscope recording
                else:
                    if StartTime == InitialStartTime: # just a subsession
                        StartTime = previousEndTime + 1/minian_freq #  +1 frame in seconds
                        StartTimeMiniscope= StartTime-InitialStartTime
                    else:  
                        InitialStartTime=StartTime # this is a new session
                        firstframe=0
                        StartTimeMiniscope=0 
                        

                # Remove bad units from recordings

                C=dict_Calcium[session]
                D=dict_Deconv[session] 
                unit_to_drop=dict_TodropFile[session]    

                C_sel=C.drop_sel(unit_id=unit_to_drop)
                D_sel=D.drop_sel(unit_id=unit_to_drop)

                Calcium = pd.DataFrame(C_sel, index=C_sel['unit_id'])
                Deconv = pd.DataFrame(D_sel, index=D_sel['unit_id'])

                indexMappList=mapping_sess[session]
                kept_uniq_unit_List=[]
                for unit in Calcium.index:
                    indexMapp = np.where(indexMappList == unit)[0]
                    kept_uniq_unit_List.append(f"{mice}{str(indexMapp).replace('[','').replace(']','')}")

                nb_unit=len(Calcium)
                if nb_unit==0:
                    continue  # next iteration

                Carray=Calcium.values.T.astype(float)

                StartFrame_msec=TimeStamps_miniscope['Time Stamp (ms)'][TimeStamps_miniscope['Frame Number'][firstframe]]
                LastFrame_msec=TimeStamps_miniscope['Time Stamp (ms)'][TimeStamps_miniscope['Frame Number'][firstframe+len(Calcium.T)-1]]
                TS_miniscope_sub=TimeStamps_miniscope['Time Stamp (ms)'].iloc[firstframe:firstframe+len(Calcium.T)]
                rec_dur=len(Calcium.T)

                rec_dur_sec= (LastFrame_msec - StartFrame_msec)/1000
                
                nb_of_previousframe=firstframe 

                firstframe+=rec_dur


                # Deal with dropped frames (failure to acquire miniscope images)

                list_droppedframes = literal_eval(dict_Stamps[session][0][3])    
                numbdropfr= 0   
                droppedframes_inrec=[]
                for item in list_droppedframes: 
                    if item < (round(StartTimeMiniscope*minian_freq) + rec_dur_sec) and item > round(StartTimeMiniscope*minian_freq):
                        numbdropfr+=1                        

                EndTime = StartTime + rec_dur_sec # (upd_rec_dur/minian_freq) # in seconds
                previousEndTime=EndTime 

                
                # Align Oscillations to miniscope start 

                UDSpropO=dict_UDSprop[session]
                UDSpropM=UDSpropO.copy()
                SWRpropO=dict_SWRprop[session]
                SWRpropM=SWRpropO.copy()

                UDSpropM=UDSpropM[UDSpropM['start time']> StartFrame_msec]
                UDSpropTrunc=UDSpropM[UDSpropM['end time']< LastFrame_msec]
                SWRpropM=SWRpropM[SWRpropM['start time']> StartFrame_msec]
                SWRpropTrunc=SWRpropM[SWRpropM['end time']< LastFrame_msec]
                
                HalfUDS  = round(durationUDS*minian_freq)
                HalfSWR = round(durationSWR*minian_freq)

                nb_uds = UDSpropTrunc.shape[0]
                nb_swr = SWRpropTrunc.shape[0]
                

                for unit in range(nb_unit): 
                    indexMapp = np.where(mapping_sess[session] == Calcium.index[unit])[0]
                    
                    if len(indexMapp)>0 : # The neuron needs to be in the cross-registration
                        
                        Carray_unit =Carray[:,unit]

                        #######################################################################################
                                                            # for UDs #
                        #######################################################################################

                        """
                        for coup in Coupling:
                            for ctx in CTX:            
                                locals()[f'ActivityCa_{coup}Uds{ctx}']=[] 
                        
                        prevuds=[]

                        for Puds in UDSpropTrunc.index:
                            
                            # Get the calcium and spike trace associated with the UDS
                            lag = random.randint(-15*1000, -5*1000) if permuted else 0
    
                            startUDS=UDSpropTrunc.loc[Puds, "start time"] - lag
                            endUDS=UDSpropTrunc.loc[Puds, "end time"]  - lag  
                            ctxUDS=UDSpropTrunc.loc[Puds, "CTX"]                
                            diffUDS=UDSpropTrunc.loc[Puds, "LocalGlobal"]                
                            StartLocUDS=UDSpropTrunc.loc[Puds, "StartingLoc"]   
                            closestUDS=UDSpropTrunc.loc[Puds, "DistanceClosest"]    

                            endPreviousUDS=UDSpropTrunc.loc[prevuds, "end time"] if prevuds else startUDS-durationUDS*1000 #line and not index cause sometimes, index are not ordered    
                            prevuds=Puds

                            if 1==1: # startUDS - endPreviousUDS >= durationUDS*500 : # if the UDS is not too close from the end of previous one 

                                TooEarlyUDS=startUDS-durationUDS*1000<StartFrame_msec # too close to the begining of the recording
                                TooLateUDS=startUDS+durationUDS*1000>LastFrame_msec # too close to the end of the recording
                                
                            
                                if not( TooEarlyUDS or TooLateUDS):

                                    if ctxUDS=='S1':
                                        cLocalS1+=1 if unit==1 else 0
                                    elif ctxUDS=='PFC': 
                                        cLocalPFC+=1 if unit==1 else 0
                                    elif ctxUDS=='RSC': 
                                        cGlobal+=1 if unit==1 else 0    

                                    # Find the index of the closest value in the column
                                    Frame_UDS_start_all = (TS_miniscope_sub - startUDS).abs().idxmin()
                                    Frame_UDS_start=Frame_UDS_start_all-nb_of_previousframe

                                    CaTrace = list(Carray_unit[Frame_UDS_start-HalfUDS:Frame_UDS_start+HalfUDS])

                                    ActivityCa_Uds=locals()[f'ActivityCa_Uds{ctxUDS}']
                                    ActivityCa_Uds.append(CaTrace)

                                    # Define if that spindle is coupled with a SWR or not

                                    UDS_statut=[]
                                    startSWRList = SWRpropTrunc["start time"].values
                                    ctxSWRList = SWRpropTrunc["CTX"].values
                                    delaiSWRUDS=None
                                    UDS_statut= 'UnCoupled'
                                    cUnCoupled+=1 if unit==1 else 0
                                    ctxSWRcoupled=''
                                    IsTrue= False
                                    if len(startSWRList)>0:                                        
                                        # if there is a SWR during the UDS
                                        startClosest_SWR_idx= next((i for i, x in enumerate((startSWRList - startUDS)) if x >= 0), -1) #(np.abs(startUDSList - startSwr)).argmin()
                                        if startClosest_SWR_idx != -1:
                                            startClosest_SWR = startSWRList[startClosest_SWR_idx]
                                            IsTrue = is_between(startSWRList, startUDS, endUDS)
                                            if IsTrue: 
                                                ctxSWR=ctxSWRList[startClosest_SWR_idx]
                                                ctxSWRcoupled=ctxSWR
                                                UDS_statut = 'PostCoupled'
                                                cPostCoupled+=1 if unit==1 else 0  
                                                cUnCoupled-=1 if unit==1 else 0 
                                                delaiSWRUDS = startClosest_SWR - startUDS 

                                        # if there is a SWR before the UDS
                                        startClosest_SWR_idx= next((i for i in range(len((startSWRList - startUDS)) - 1, -1, -1) if (startSWRList - startUDS)[i] < 0), -1)
                                        if startClosest_SWR_idx != -1:
                                            startClosest_SWR = startSWRList[startClosest_SWR_idx]
                                            distance = abs(startClosest_SWR - startUDS)
                                            if (distance < before):
                                                ctxSWR=ctxSWRList[startClosest_SWR_idx] 
                                                ctxSWRcoupled=ctxSWR
                                                if UDS_statut == 'PostCoupled':
                                                    UDS_statut = 'PrePostCoupled'
                                                    cPrePostCoupled+=1 if unit==1 else 0
                                                    cPostCoupled-=1 if unit==1 else 0   
                                                    delaiSWRUDS = startClosest_SWR - startUDS      
                                                else:   
                                                    UDS_statut = 'PreCoupled'
                                                    cPreCoupled+=1 if unit==1 else 0   
                                                    cUnCoupled-=1 if unit==1 else 0 
                                                    delaiSWRUDS = startClosest_SWR - startUDS    

                                    ActivityCa_UdsCp=locals()[f'ActivityCa_{UDS_statut}Uds{ctxUDS}']
                                    ActivityCa_UdsCp.append(CaTrace)


                                    # Fill the big summary table Spindles_GlobalResults

                                    UDS_GlobalResults.loc[counter, 'Mice'] = mice
                                    UDS_GlobalResults.loc[counter, 'NeuronType'] = NeuronType

                                    UDS_GlobalResults.loc[counter, 'Session'] = session
                                    UDS_GlobalResults.loc[counter, 'Session_Date'] = session_date 
                                    UDS_GlobalResults.loc[counter, 'Session_Time'] = session_time
                                    UDS_GlobalResults.loc[counter, 'Day'] = int(day)
                                    UDS_GlobalResults.loc[counter, 'Trial'] = int(trial)                    

                                    UDS_GlobalResults.loc[counter, 'Unique_Unit'] = indexMapp 
                                    UDS_GlobalResults.loc[counter, 'UnitNumber'] = unit 
                                    UDS_GlobalResults.loc[counter, 'UnitValue'] = Calcium.index[unit]                    
                                    UDS_GlobalResults.loc[counter, 'Unit_ID'] = mice + str(indexMapp).replace('[','').replace(']','')

                                    centroids_sess=centroids[centroids['session']==session]
                                    UDS_GlobalResults.loc[counter, 'UnitLocation'] = [centroids_sess[centroids_sess['unit_id']==Calcium.index[unit]]['height'].tolist(), centroids_sess[centroids_sess['unit_id']==Calcium.index[unit]]['width'].tolist()] 

                                    UDS_GlobalResults.loc[counter, 'ExpeType'] =  session_type

                                    UDS_GlobalResults.loc[counter, 'UDSStatut'] = UDS_statut
                                    UDS_GlobalResults.loc[counter, 'UDSStartLocation'] = StartLocUDS
                                    UDS_GlobalResults.loc[counter, 'GlobalUDS'] = diffUDS
                                    UDS_GlobalResults.loc[counter, 'SWRLoc'] = ctxSWRcoupled
                                    UDS_GlobalResults.loc[counter, 'UDSNumber'] = Puds
                                    UDS_GlobalResults.loc[counter, 'UDSDuration'] = endUDS- startUDS                        
                                    UDS_GlobalResults.loc[counter, 'SWR_inside_UDS'] = IsTrue
                                    UDS_GlobalResults.loc[counter, 'DistanceSWR_UDS'] = delaiSWRUDS 
                                    UDS_GlobalResults.loc[counter, 'DistanceClosestUDS'] = closestUDS 

                                    for k, v in osc_extra(UDSpropTrunc.loc[Puds]).items():
                                        UDS_GlobalResults.loc[counter, k] = v
                                    
                                    durOsc=round(durationUDS*minian_freq)  
                                    
                                    UDS_GlobalResults.loc[counter, 'AUC_1stQuarter'] = 2 * np.trapz(CaTrace[:round(durOsc/2)],np.arange(0,len(CaTrace[:round(durOsc/2)]),1)) # *2 cause to be per sec
                                    UDS_GlobalResults.loc[counter, 'AUC_2ndQuarter'] = 2 * np.trapz(CaTrace[round(durOsc/2):durOsc],np.arange(0,len(CaTrace[round(durOsc/2):durOsc]),1))
                                    UDS_GlobalResults.loc[counter, 'AUC_3rdQuarter'] = 2 * np.trapz(CaTrace[durOsc:durOsc+round(durOsc/2)],np.arange(0,len(CaTrace[durOsc:durOsc+round(durOsc/2)]),1))    
                                    UDS_GlobalResults.loc[counter, 'AUC_4thQuarter'] = 2 * np.trapz(CaTrace[durOsc+round(durOsc/2):],np.arange(0,len(CaTrace[durOsc+round(durOsc/2):]),1))          
                                    UDS_GlobalResults.loc[counter, 'AUC_1stHalf'] = np.trapz(CaTrace[:durOsc],np.arange(0,len(CaTrace[:durOsc]),1))          
                                    UDS_GlobalResults.loc[counter, 'AUC_2ndHalf'] = np.trapz(CaTrace[durOsc:],np.arange(0,len(CaTrace[durOsc:]),1))        

                                    UDS_GlobalResults.loc[counter, 'FR_1stQuarter'] = 2 * np.sum(CaTrace[:round(durOsc/2)]) # *2 cause to be in Hz
                                    UDS_GlobalResults.loc[counter, 'FR_2ndQuarter'] = 2 * np.sum(CaTrace[round(durOsc/2):durOsc])
                                    UDS_GlobalResults.loc[counter, 'FR_3rdQuarter'] = 2 * np.sum(CaTrace[durOsc:durOsc+round(durOsc/2)])          
                                    UDS_GlobalResults.loc[counter, 'FR_4thQuarter'] = 2 * np.sum(CaTrace[durOsc+round(durOsc/2):])          
                                    UDS_GlobalResults.loc[counter, 'FR_1stHalf'] = np.sum(CaTrace[:durOsc])          
                                    UDS_GlobalResults.loc[counter, 'FR_2ndHalf'] = np.sum(CaTrace[durOsc:])     

                            
                                    counter+=1    
                                                    
                        ## Peristimulus Time Histogram 
                        for ctx in CTX: 
                            for coup in Coupling: 
                                # All Ca traces for each spindles per Unique unit (according to cross-registration)
                                ActivityCa = locals()[f'ActivityCa_{coup}Uds{ctx}']
                                dict_All_ActivityCa = locals()[f'dict_All_ActivityCa_{coup}UDS{ctx}_{drug}']
                                if len(indexMapp) > 0: #not empty --> cause some units are not in the cross registration..! Need to know why    
                                    if len(ActivityCa)>0 :                                
                                        if np.shape(np.array(ActivityCa))[1] == int(norm_freq*durationUDS*2):  #normalize traces to the same frequency rate         
                                            ActivityCa= np.reshape(np.array(ActivityCa), (-1, len(np.array(ActivityCa)))) if np.ndim(ActivityCa) == 1 else np.array(ActivityCa)    
                                            key=mice + str(indexMapp).replace('[','').replace(']','')
                                            dict_All_ActivityCa[key] = np.append(dict_All_ActivityCa[key], np.array(ActivityCa), axis=0) if key in dict_All_ActivityCa else np.array(ActivityCa)
                                        else:
                                            dataO = np.array(ActivityCa)
                                            data= np.repeat(dataO, 2, axis=0) if dataO.shape[0] == 1 else dataO
                                            x_mesh, y_mesh = np.meshgrid(np.arange(data.shape[1]), np.arange(data.shape[0]))
                                            x_new_mesh, y_new_mesh = np.meshgrid(np.linspace(0, data.shape[1] - 1, int(norm_freq*durationUDS*2)), np.linspace(0, data.shape[0] - 1, np.shape(data)[0]))
                                            resampled_dataO = griddata((x_mesh.flatten(), y_mesh.flatten()), data.flatten(), (x_new_mesh, y_new_mesh), method='linear')
                                            resampled_data= resampled_dataO[0,:] if dataO.shape[0] == 1 else resampled_dataO
                                            resampled_data= np.reshape(resampled_data, (-1, len(resampled_data))) if np.ndim(resampled_data) == 1 else resampled_data
                                            key=mice + str(indexMapp).replace('[','').replace(']','')
                                            dict_All_ActivityCa[key] = np.append(dict_All_ActivityCa[key], np.array(resampled_data), axis=0) if key in dict_All_ActivityCa else np.array(resampled_data)

                        """

                        #######################################################################################
                                                            # for SWRs #
                        #######################################################################################
                        
                        for coup in Coupling:
                            for ctx2 in CTX2:                                     
                                locals()[f'ActivityCa_{coup}swr{ctx2}']=[] #For each unit 

                        prevSWR=[]
                        for Pswr in SWRpropTrunc.index: 

                            # Get the calcium and spike trace associated with the SWR
                            lag = random.randint(-15*1000, -5*1000) if permuted else 0

                            startSwr=SWRpropTrunc.loc[Pswr, "start time"] - lag
                            endSwr=SWRpropTrunc.loc[Pswr, "end time"] - lag
                            ctxSWR=SWRpropTrunc.loc[Pswr, "CTX"]                
                            diffSWR=SWRpropTrunc.loc[Pswr, "LocalGlobal"]                
                            StartLocSWR=SWRpropTrunc.loc[Pswr, "StartingLoc"] 
                            closestSWR=SWRpropTrunc.loc[Pswr, "DistanceClosest"] 

                            endPreviousSwr=SWRpropTrunc.loc[prevSWR, "end time"] if prevSWR else startSwr-durationSWR*1000                             
                            prevSWR=Pswr

                            if 1==1: #startSwr - endPreviousSwr >= durationSWR*500 : # if the spindle is not too close from the end of previous one 
                                
                                TooEarlySWR=startSwr-durationSWR*1000<StartFrame_msec # too close to the begining of the recording
                                TooLateSWR=startSwr+durationSWR*1000>LastFrame_msec # too close to the end of the recording
                                
                                if not (TooEarlySWR or TooLateSWR):

                                    if ctxSWR=='CA1':
                                        cLocalCA1+=1 if unit==1 else 0
                                    elif ctxSWR=='RSC': 
                                        cLocalRSC+=1 if unit==1 else 0
                                    elif ctxSWR=='CA1RSC': 
                                        cGlobalSWR+=1 if unit==1 else 0    

                                    Frame_SWR_start_all = (TS_miniscope_sub - startSwr).abs().idxmin()
                                    Frame_SWR_start=Frame_SWR_start_all-nb_of_previousframe

                                    CaTrace = list(Carray_unit[Frame_SWR_start-HalfSWR:Frame_SWR_start+HalfSWR])

                                    ActivityCa_swr=locals()[f'ActivityCa_swr{ctxSWR}']
                                    ActivityCa_swr.append(CaTrace)

                                    # Define if that SWR is coupled with a UDS or not

                                    SWR_statut=[]
                                    startUDSList = UDSpropTrunc["start time"].values   # modification : tableaux numpy
                                    endUDSList = UDSpropTrunc["end time"].values
                                    ctxUDSList = UDSpropTrunc["CTX"].values
                                    delaiSWRUDS=None
                                    SWR_statut= 'UnCoupled'
                                    cUnCoupledSWR+=1 if unit==1 else 0
                                    ctxUDScoupled=''
                                    IsTrue= False
                                    if len(startUDSList)>0:
                                        # if there is a spindle start before the SWR
                                        startClosest_UDS_idx= next((i for i in range(len((startUDSList - startSwr)) - 1, -1, -1) if (startUDSList - startSwr)[i] < 0), -1)
                                        if startClosest_UDS_idx != -1: 
                                            startClosest_UDS = startUDSList[startClosest_UDS_idx]
                                            endClosest_UDS=endUDSList[startClosest_UDS_idx]
                                            IsTrue = startSwr>startClosest_UDS and startSwr<endClosest_UDS #SWR inside the UDS
                                            if IsTrue: 
                                                ctxUDScoupled=ctxUDSList[startClosest_UDS_idx]
                                                SWR_statut = 'PostCoupled'
                                                cPostCoupledSWR+=1 if unit==1 else 0
                                                cUnCoupledSWR-=1 if unit==1 else 0
                                                delaiSWRUDS= startClosest_UDS - startSwr 
                                        
                                        # if there is a spindle after the SWR
                                        startClosest_UDS_idx= next((i for i, x in enumerate((startUDSList - startSwr)) if x >= 0), -1) 
                                        if startClosest_UDS_idx != -1: 
                                            startClosest_UDS = startUDSList[startClosest_UDS_idx]
                                            endClosest_UDS=endUDSList[startClosest_UDS_idx]
                                            distance = startClosest_UDS - startSwr 
                                            if distance<before: 
                                                ctxUDScoupled=ctxUDSList[startClosest_UDS_idx]
                                                if SWR_statut == 'PostCoupled':
                                                    SWR_statut = 'PrePostCoupled'
                                                    cPrePostCoupledSWR+=1 if unit==1 else 0
                                                    cPostCoupledSWR-=1 if unit==1 else 0
                                                    delaiSWRUDS= distance
                                                else:
                                                    SWR_statut = 'PreCoupled'
                                                    cPreCoupledSWR+=1 if unit==1 else 0
                                                    cUnCoupledSWR-=1 if unit==1 else 0
                                                    delaiSWRUDS=distance                                         

                                    ActivityCa_swrCp=locals()[f'ActivityCa_{SWR_statut}swr{ctxSWR}']
                                    ActivityCa_swrCp.append(CaTrace)
                                    
                                    # Fill the big summary table SWR_GlobalResults

                                    SWR_GlobalResults.loc[counter2, 'Mice'] = mice
                                    SWR_GlobalResults.loc[counter2, 'NeuronType'] = NeuronType

                                    SWR_GlobalResults.loc[counter2, 'Session'] = session
                                    SWR_GlobalResults.loc[counter2, 'Session_Date'] = session_date 
                                    SWR_GlobalResults.loc[counter2, 'Session_Time'] = session_time                    
                                    SWR_GlobalResults.loc[counter2, 'Day'] = int(day)        # modification
                                    SWR_GlobalResults.loc[counter2, 'Trial'] = int(trial)    # modification                  

                                    SWR_GlobalResults.loc[counter2, 'Unique_Unit'] = indexMapp 
                                    SWR_GlobalResults.loc[counter2, 'UnitNumber'] = unit 
                                    SWR_GlobalResults.loc[counter2, 'UnitValue'] = Calcium.index[unit]                    
                                    SWR_GlobalResults.loc[counter2, 'Unit_ID'] = mice + str(indexMapp).replace('[','').replace(']','')
                                                                                                                        
                                    centroids_sess=centroids[centroids['session']==session]
                                    SWR_GlobalResults.loc[counter2, 'UnitLocation'] = [centroids_sess[centroids_sess['unit_id']==Calcium.index[unit]]['height'].tolist(), centroids_sess[centroids_sess['unit_id']==Calcium.index[unit]]['width'].tolist()] 

                                    SWR_GlobalResults.loc[counter2, 'ExpeType'] =  session_type


                                    SWR_GlobalResults.loc[counter2, 'SWRStatut'] = SWR_statut
                                    SWR_GlobalResults.loc[counter2, 'SWRStartLocation'] = StartLocSWR
                                    SWR_GlobalResults.loc[counter2, 'GlobalSWR'] = diffSWR
                                    SWR_GlobalResults.loc[counter2, 'UDSLoc'] = ctxUDScoupled
                                    SWR_GlobalResults.loc[counter2, 'SWRNumber'] = Pswr
                                    SWR_GlobalResults.loc[counter2, 'SWRDuration'] = endSwr- startSwr
                                    SWR_GlobalResults.loc[counter2, 'SWR_inside_UDS'] = IsTrue
                                    SWR_GlobalResults.loc[counter2, 'DistanceSWR_UDS'] = delaiSWRUDS 
                                    SWR_GlobalResults.loc[counter2, 'DistanceClosestSWR'] = closestSWR

                                    for k, v in osc_extra(SWRpropTrunc.loc[Pswr]).items():
                                        SWR_GlobalResults.loc[counter2, k] = v  

                                    durOsc=round(durationSWR*minian_freq)  
                                    
                                    SWR_GlobalResults.loc[counter2, 'AUC_1stQuarter'] = 2 * np.trapz(CaTrace[:round(durOsc/2)],np.arange(0,len(CaTrace[:round(durOsc/2)]),1)) # *2 cause to be per sec
                                    SWR_GlobalResults.loc[counter2, 'AUC_2ndQuarter'] = 2 * np.trapz(CaTrace[round(durOsc/2):durOsc],np.arange(0,len(CaTrace[round(durOsc/2):durOsc]),1))
                                    SWR_GlobalResults.loc[counter2, 'AUC_3rdQuarter'] = 2 * np.trapz(CaTrace[durOsc:durOsc+round(durOsc/2)],np.arange(0,len(CaTrace[durOsc:durOsc+round(durOsc/2)]),1))    
                                    SWR_GlobalResults.loc[counter2, 'AUC_4thQuarter'] = 2 * np.trapz(CaTrace[durOsc+round(durOsc/2):],np.arange(0,len(CaTrace[durOsc+round(durOsc/2):]),1))          
                                    SWR_GlobalResults.loc[counter2, 'AUC_1stHalf'] = np.trapz(CaTrace[:durOsc],np.arange(0,len(CaTrace[:durOsc]),1))          
                                    SWR_GlobalResults.loc[counter2, 'AUC_2ndHalf'] = np.trapz(CaTrace[durOsc:],np.arange(0,len(CaTrace[durOsc:]),1))          

                                    SWR_GlobalResults.loc[counter2, 'FR_1stQuarter'] = 2 * np.sum(CaTrace[:round(durOsc/2)]) # *2 cause to be in Hz
                                    SWR_GlobalResults.loc[counter2, 'FR_2ndQuarter'] = 2 * np.sum(CaTrace[round(durOsc/2):durOsc])
                                    SWR_GlobalResults.loc[counter2, 'FR_3rdQuarter'] = 2 * np.sum(CaTrace[durOsc:durOsc+round(durOsc/2)])          
                                    SWR_GlobalResults.loc[counter2, 'FR_4thQuarter'] = 2 * np.sum(CaTrace[durOsc+round(durOsc/2):])          
                                    SWR_GlobalResults.loc[counter2, 'FR_1stHalf'] = np.sum(CaTrace[:durOsc])          
                                    SWR_GlobalResults.loc[counter2, 'FR_2ndHalf'] = np.sum(CaTrace[durOsc:])      
 
                                    counter2+=1  
                            #else: 
                            #    print("/!\ SWR too close to the end of the previous one,", session, ", SWR n°", Pswr, ", Start SWR =",  round(startSwr/1000,1), "s") if unit==0 else None

                        ## Peristimulus Time Histogram 
                        for ctx2 in CTX2: 
                            for coup in Coupling:                                                                                              
                                # All Ca traces for each spindles per Unique unit (according to cross-registration)
                                ActivityCa = locals()[f'ActivityCa_{coup}swr{ctx2}']
                                dict_All_ActivityCa = locals()[f'dict_All_ActivityCa_{coup}SWR{ctx2}_{drug}']
                                if len(ActivityCa)>0 :                                  
                                    if np.shape(np.array(ActivityCa))[1] == int(norm_freq*durationSWR*2):   #normalize traces to the same frequency rate    
                                        ActivityCa= np.reshape(np.array(ActivityCa), (-1, len(np.array(ActivityCa)))) if np.ndim(ActivityCa) == 1 else np.array(ActivityCa)    
                                        key=mice + str(indexMapp).replace('[','').replace(']','')
                                        dict_All_ActivityCa[key] = np.append(dict_All_ActivityCa[key], np.array(ActivityCa), axis=0) if key in dict_All_ActivityCa else np.array(ActivityCa)
                                    else:
                                        dataO = np.array(ActivityCa)
                                        data= np.repeat(dataO, 2, axis=0) if dataO.shape[0] == 1 else dataO
                                        x_mesh, y_mesh = np.meshgrid(np.arange(data.shape[1]), np.arange(data.shape[0]))
                                        x_new_mesh, y_new_mesh = np.meshgrid(np.linspace(0, data.shape[1] - 1, int(norm_freq*durationSWR*2)), np.linspace(0, data.shape[0] - 1, np.shape(data)[0]))
                                        resampled_dataO = griddata((x_mesh.flatten(), y_mesh.flatten()), data.flatten(), (x_new_mesh, y_new_mesh), method='linear')
                                        resampled_data= resampled_dataO[0,:] if dataO.shape[0] == 1 else resampled_dataO
                                        resampled_data= np.reshape(resampled_data, (-1, len(resampled_data))) if np.ndim(resampled_data) == 1 else resampled_data
                                        key=mice + str(indexMapp).replace('[','').replace(']','')
                                        dict_All_ActivityCa[key] = np.append(dict_All_ActivityCa[key], np.array(resampled_data), axis=0) if key in dict_All_ActivityCa else np.array(resampled_data)
                
    #######################################################################################
                            # Save Spindles & SWR analysis #
    #######################################################################################
    # Do average Calcium & Spike results for Spindles & SWR Peristimulus Time Histogram 
    
    with open(folder_to_save / f'UDS_Global_{mice}.pkl', 'wb') as pickle_file:
        pickle.dump(UDS_GlobalResults, pickle_file)   

    with open(folder_to_save / f'SWR_Global_{mice}.pkl', 'wb') as pickle_file:
        pickle.dump(SWR_GlobalResults, pickle_file)

    Data=['Ca']
    for data in Data:   
        for ctx in CTX: 
            for coup in Coupling:
                for drug in drugs:      
                    dict_All_Activity=locals()[f'dict_All_Activity{data}_{coup}UDS{ctx}_{drug}']
                    filenameOut = folder_to_save / f'UDS_{data}PSTH_{coup}{ctx}{mice}.pkl' #keep each responses of each cells for all rec UDS
                    with open(filenameOut, 'wb') as pickle_file:
                        pickle.dump(dict_All_Activity, pickle_file)
        for ctx2 in CTX2: 
            for coup in Coupling:
                for drug in drugs:                
                    dict_All_Activity=locals()[f'dict_All_Activity{data}_{coup}SWR{ctx2}_{drug}']
                    filenameOut = folder_to_save / f'SWR_{data}PSTH_{coup}{ctx2}{mice}.pkl' #keep each responses of each cells for all rec SWR
                    with open(filenameOut, 'wb') as pickle_file:
                        pickle.dump(dict_All_Activity, pickle_file)

if __name__ == "__main__":

    paths = list(Path(dir).glob('**/Allocentric_task/mappings_Oct10_edited.pkl'))

    cpus = multiprocessing.cpu_count()
    print(cpus, 'CPUs found, dividing the', len(paths), 'mouse to each worker.')

        
    # run in parallel
    with ProcessPoolExecutor(max_workers=cpus) as ex:
        results = list(ex.map(process_file, paths))


    Data='Ca'
    Drug=''
    Couplings=list(Coupling)
    mice = sorted({p.parents[1].name for p in paths})

    folder_to_save2 = folder_to_save   # fichiers regroupés (PSTH, Global .pkl/.csv/.xlsx) dans le même dossier que les fichiers par souris

    Oscillations={'SWR'}
    for Osc in Oscillations:
        if Osc == 'SWR':
            Ctx= {'CA1', 'RSC'}
        elif Osc == 'UDS': 
            Ctx= {'S1', 'PFC', 'RSC'}
        for ctx in Ctx:
            pooled2 = {}
            for coup in Couplings:
                pooled = {}
                for mouse in mice: 
                    filename=f"{folder_to_save}/{Osc}_{Data}PSTH_{coup}{ctx}{mouse}.pkl"
                    with open(filename, 'rb') as pickle_file:
                        data = pickle.load(pickle_file)  # assume dict of dicts
                    for key, value in data.items():
                        pooled[key]=value            
                        if coup == '':   # '' contient déjà tous les SWR : on ne prend que lui pour le fichier global
                            pooled2[key] = np.concatenate((value, pooled2[key]))  if key in pooled2 else np.array(value) 
                with open(os.path.join(folder_to_save2, f"{Osc}_{Data}PSTH_{coup}{ctx}.pkl"), "wb") as f:
                    pickle.dump(pooled, f)
            with open(os.path.join(folder_to_save2, f"{Osc}_{Data}PSTH_{ctx}.pkl"), "wb") as f:
                pickle.dump(pooled2, f)
                
    Oscillations={'SWR'}
    for Osc in Oscillations:
        pooled=pd.DataFrame()
        for mouse in mice: 
            with open(f"{folder_to_save}/{Osc}_Global_{mouse}.pkl", "rb") as f:
                data = pickle.load(f)
            pooled= pd.concat([pooled, data], ignore_index=True)          
        with open(os.path.join(folder_to_save2, f"{Osc}_Global.pkl"), "wb") as f:
            pickle.dump(pooled, f)
        pooled.to_csv(os.path.join(folder_to_save2, f"{Osc}_Global.csv"), index=False)    
        if len(pooled) < 1_048_576:
            try:
                pooled.to_excel(os.path.join(folder_to_save2, f"{Osc}_Global.xlsx"), index=False)
            except ModuleNotFoundError:
                print("openpyxl manquant : pip install openpyxl, puis relancer")
        else:
            print(f"{len(pooled)} lignes : trop pour Excel (max 1 048 576). Utilise {Osc}_Global.csv ou .pkl")
        print("Fichiers regroupés écrits dans :", folder_to_save2)