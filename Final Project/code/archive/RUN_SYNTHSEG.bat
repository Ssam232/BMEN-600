@echo off
rem Double-click to compute total intracranial volume (SynthSeg) for every scan in .\input
rem Safe to close and double-click again: it continues where it stopped. Results: synthseg\etiv.csv
title SynthSeg - total intracranial volume (leave this window open)
cd /d "%~dp0"
if not exist "%~dp0synthseg" mkdir "%~dp0synthseg"
echo Making sure the FreeSurfer image is downloaded (first time: several GB)...
docker pull freesurfer/freesurfer:7.4.1
set LIC=--no-license
if exist "%~dp0license.txt" set LIC=--license "%~dp0license.txt"
set PARTS=
if exist "%USERPROFILE%\Downloads\CSF Run\ADNI Participants.xlsx" set PARTS=--participants "%USERPROFILE%\Downloads\CSF Run\ADNI Participants.xlsx"
python -u run_synthseg.py %LIC% %PARTS% --threads 12 --console-log "%~dp0synthseg\console.log"
echo.
echo Finished. Results: %~dp0synthseg\etiv.csv   (log: synthseg\console.log)
pause
