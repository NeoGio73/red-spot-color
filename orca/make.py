# writes the RedSpot_ORCA folder from the shapes in calculations/vibration/data
import json, os, shutil
H=os.path.dirname(os.path.abspath(__file__)); C=H+'/../calculations/vibration/data'; O=H+'/RedSpot_ORCA'
shutil.rmtree(O,ignore_errors=True); os.makedirs(O)
SETS=[('1_diazo','DZ2','diazo',0,'diazo compound C4H6N2, one C=C'),
      ('2_azobenzene_check','AB','azobenzene',0,'trans-azobenzene C12H10N2, checks the method against measured values'),
      ('3_azo_one_CC','AZ1','azo_one',0,'azo compound C6H10N2, one C=C on each side'),
      ('4_azo_two_CC','AZ2','azo_two',0,'azo compound C10H14N2, two C=C on each side'),
      ('5_chain_7C','Cy7','chain7',1,'7-carbon chain C7H11N2+, a nitrogen on each end'),
      ('6_azo_one_CC_cis','AZ1c','azo_one_cis',0,'cis azo compound C6H10N2, one C=C on each side'),
      ('7_azobenzene_cis_check','ABc','azobenzene_cis',0,'cis-azobenzene C12H10N2, checks the method against measured values'),
      ('8_azo_two_CC_cis','AZ2c','azo_two_cis',0,'cis azo compound C10H14N2, two C=C on each side')]
LV='CAM-B3LYP def2-TZVP(-f) def2/J RIJCOSX TightSCF'
crlf=lambda p,t: open(p,'w',newline='').write(t.replace('\r','').replace('\n','\r\n'))
for f,k,n,q,desc in SETS:
    p=f'{C}/vib_{k}.json'; d=json.load(open(p if os.path.exists(p) else f'{C}/shape_{k}.json')); os.makedirs(f'{O}/{f}')
    xyz='\n'.join('%-2s %12.6f %12.6f %12.6f'%(e,*p) for e,p in zip(d['el'],d['x']))
    crlf(f'{O}/{f}/{n}.inp',f"""# {desc}
# Step 1: best geometry and vibrations of the ground state
! {LV} TightOpt Freq
%maxcore 3000
%pal nprocs 8 end

* xyz {q} 1
{xyz}
*
""")
    crlf(f'{O}/{f}/{n}_abs.inp',f"""# {desc}
# Step 2: first absorption band, with vibration (Franck-Condon and Herzberg-Teller)
! {LV} ESD(ABS)
%maxcore 3000
%pal nprocs 8 end
%tddft
  nroots 5
  iroot 1
end
%esd
  gshessian "{n}.hess"
  hessflag vg
  doht true
  temp 298.15
  lines gauss
  inlinew 250
end

* xyzfile {q} 1 {n}.xyz
""")
jobs='\n'.join(f'call :molecule {f} {n}\nif errorlevel 1 goto stopped' for f,k,n,q,_ in SETS)
crlf(O+'/RUN_ALL.bat',r'''@echo off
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
'''+jobs+r'''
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
''')
cp='\n'.join(f'call :get {f} {n}' for f,k,n,q,_ in SETS)
crlf(O+'/COLLECT_RESULTS.bat',r'''@echo off
cd /d "%~dp0"
if not exist RESULTS mkdir RESULTS
'''+cp+r'''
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
''')
crlf(O+'/START_HERE.txt','''RED SPOT BANDS: ORCA RUN ON OMEN

What it does: an independent check of the cloud results, with a larger basis
set and ORCA's own treatment of vibration. Eight molecules, two runs each.

 1. Wait until the ORCA calculation that is running now has finished.
 2. Copy this folder to F:\\RedSpot_ORCA (a path with no spaces). If you have the
    older folder with five molecules, copy this one over it. Finished runs stay.
 3. Double-click RUN_ALL.bat and leave its window open.
    If ORCA is still busy, it says so and starts nothing.
 4. Look at the first line that says "diazo_abs: finished". The diazo compound is
    the smallest molecule, so it shows first whether everything works.
 5. If the window says FAILED, stop there and send Claude the .out file it names.
 6. If Omen shuts down or you close the window, double-click RUN_ALL.bat again.
    Finished calculations are skipped.
 7. When it says ALL FINISHED, double-click COLLECT_RESULTS.bat.
 8. Upload the files in the RESULTS folder to the chat.

Settings: CAM-B3LYP, def2-TZVP(-f), gas phase, 298 K, 8 cores, 3000 MB per core.
The .spectrum files give absorption in L/(mol cm) against wavenumber in cm-1.
These files were written for ORCA 6.1.1. The first job (diazo) ran on Omen in
7 min 18 s. All eight molecules may take one and a half to two days.

What the cloud run gave, for comparison (6-31G(d) basis set, 300 K)

  Molecule                      Band center   Strength, L/(mol cm)
  diazo                         502 nm        21
  azobenzene                    460 nm        590   (measured: 443 nm, 460)
  azo_one                       426 nm        180
  azo_two                       429 nm        1190
  chain7, before correction     370 nm        233000
  azo_one_cis                   454 nm        1550
  azobenzene_cis                448 nm        not run with vibration (measured: 425 nm,
                                              1050, with a second band at 453 nm, 510)
  azo_two_cis                   not finished
''')
