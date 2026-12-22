@echo off
cd /d "%~dp0"
if not exist RESULTS mkdir RESULTS
call :get 1_diazo diazo
call :get 2_azobenzene_check azobenzene
call :get 3_azo_one_CC azo_one
call :get 4_azo_two_CC azo_two
call :get 5_chain_7C chain7
call :get 6_azo_one_CC_cis azo_one_cis
call :get 7_azobenzene_cis_check azobenzene_cis
call :get 8_azo_two_CC_cis azo_two_cis
echo.
echo Done. Upload every file in the RESULTS folder to the chat.
pause
exit /b 0

:get
if exist %1\%2_abs.spectrum copy /Y %1\%2_abs.spectrum RESULTS\%2_spectrum.txt >nul
if exist %1\%2_abs.out copy /Y %1\%2_abs.out RESULTS\%2_abs_out.txt >nul
if exist %1\%2.out findstr /C:"cm**-1" /C:"FINAL SINGLE POINT" /C:"TERMINATED" /C:"RUN TIME" %1\%2.out > RESULTS\%2_vibrations.txt
echo %2: copied
exit /b 0
