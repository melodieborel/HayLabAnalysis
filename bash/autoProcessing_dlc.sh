#!/bin/bash

# Activate "dlc" environement before
# cd in /HayLabAnalysis/bash
#(dlc) aurelie.brecier@node14:~/HayLabAnalysis/bash$ ./autoProcessing_dlc.sh

# Define the starting directory
START_DIRS=("/crnldata/forgetting/Aurelie/MiniscopeOE_data/L1NDNF_mice/TVe/Allocentric_task/"
            "/crnldata/forgetting/Aurelie/MiniscopeOE_data/L1NDNF_mice/TVi/Allocentric_task/")

echo "Searching for folders containing .avi files in ${START_DIRS[*]}..."

# Adjust Internal Field Separator to handle spaces in folder names
IFS=$'\n'

# Loop through all the folders containing .avi files
for pathtofolder in $(find "${START_DIRS[@]}" -type f -name "*.avi" -exec dirname {} \; | sort -u); do
    
    #if [[ "$pathtofolder" == *"My_First_WebCam"* && "$pathtofolder" == *"/Cheeseboard/"* && ! -d "$pathtofolder/plot-poses" ]]; then #only process cheeseboard movies that were not already processed
    #if [[ "$pathtofolder" == *"My_First_WebCam"* && "$pathtofolder" == *"/Probe/"* && "$pathtofolder" == *"/Cheeseboard/"* && ! -d "$pathtofolder/plot-poses" ]]; then #only process cheeseboard movies that were not already processed
    if [[ "$pathtofolder" == *"My_First_WebCam"* && "$pathtofolder" == *"/Cheeseboard/"* ]]; then  #only process cheeseboard movies 

        echo "Found folder: $pathtofolder"

        rm -rf /mnt/data/TheaM_minian/* #empty mnt data
        cp -r "${pathtofolder}/"* /mnt/data/TheaM_minian/ #copy crnldata to mnt data 
        
        #srun --mem=250G --cpus-per-task=40 python /home/aurelie.brecier/HayLabAnalysis/python/DLC_2_analyze_videos.py
        #srun --partition=GPU --mem=20G --cpus-per-task=4 --gres=gpu:1g.20gb:1 python /home/thea.michel/HayLabAnalysis/python/DLC_2_analyze_videos.py
        srun --partition=GPU --mem=20G --cpus-per-task=4 --gres=gpu:nvidia_a100_80gb_pcie_1g.10gb:1 python /home/thea.michel/HayLabAnalysis/python/DLC_2_analyze_videos.py

        # Check the exit status of srun
        if [ $? -ne 0 ]; then
            echo "Error: srun failed for $pathtofolder. Skipping..."
            continue #break
        fi

        cp -r /mnt/data/TheaM_minian/* "${pathtofolder}/" #copy dlc folder of mnt data to crnldata 
        rm -rf /mnt/data/TheaM_minian/* #empty mnt data
    fi
done

# Reset IFS to default
IFS=$'\n'