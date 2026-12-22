@echo off
title Red Spot bands - ORCA
set "ORCA=F:\ORCA\orca.exe"
cd /d "%~dp0"
if not exist "%ORCA%" (
  echo ORCA was not found at %ORCA%
  echo Open this file in Notepad and correct the line that starts with: set "ORCA=
  pause
  exit /b 1
)
tasklist /FI "IMAGENAME eq orca.exe" 2>nul | find /I "orca.exe" >nul
if not errorlevel 1 (
  echo ORCA is already running on this computer.
  echo Nothing was started. Wait for that calculation to finish, then try again.
  pause
  exit /b 1
)
call :molecule 1_diazo diazo
if errorlevel 1 goto stopped
call :molecule 2_azobenzene_check azobenzene
if errorlevel 1 goto stopped
call :molecule 3_azo_one_CC azo_one
if errorlevel 1 goto stopped
call :molecule 4_azo_two_CC azo_two
if errorlevel 1 goto stopped
call :molecule 5_chain_7C chain7
if errorlevel 1 goto stopped
call :molecule 6_azo_one_CC_cis azo_one_cis
if errorlevel 1 goto stopped
call :molecule 7_azobenzene_cis_check azobenzene_cis
if errorlevel 1 goto stopped
call :molecule 8_azo_two_CC_cis azo_two_cis
if errorlevel 1 goto stopped
echo.
echo %date% %time%  ALL FINISHED. Now double-click COLLECT_RESULTS.bat
pause
exit /b 0

:stopped
echo.
echo %date% %time%  STOPPED: a calculation did not finish normally.
echo Send Claude the .out file named in the last FAILED line above.
pause
exit /b 1

:molecule
call :job %1 %2
if errorlevel 1 exit /b 1
call :job %1 %2_abs
exit /b %errorlevel%

:job
pushd "%~dp0%1"
if exist %2.out findstr /C:"ORCA TERMINATED NORMALLY" %2.out >nul 2>nul && (
  echo %2: already finished, skipped
  popd
  exit /b 0
)
if exist %2.out move /Y %2.out %2_unfinished.txt >nul
if exist %2.gbw del %2.gbw
echo %date% %time%  %2: started
"%ORCA%" %2.inp > %2.out 2>&1
findstr /C:"ORCA TERMINATED NORMALLY" %2.out >nul 2>nul
if errorlevel 1 (
  echo %date% %time%  %2: FAILED  ^(%1\%2.out^)
  popd
  exit /b 1
)
findstr /C:"***imaginary mode***" %2.out >nul 2>nul && echo    NOTE: %2 has an imaginary frequency. Tell Claude.
echo %date% %time%  %2: finished
popd
exit /b 0
