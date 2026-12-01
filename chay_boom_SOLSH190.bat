@echo off
rem chay_boom_SOLSH190.bat - sinh APDL bang Python roi chay ANSYS o che do batch
cd /d "%~dp0"
del /q run_status.txt 2>nul
echo BAT DAU %date% %time% > run_status.txt

echo [1/2] Chay Python sinh file APDL ...
py -3 gen_apdl_for_boom_SOLSH190.py > log_python.txt 2>&1
if errorlevel 1 (
  echo LOI_PYTHON >> run_status.txt
  echo Loi khi chay Python - xem log_python.txt
  pause
  exit /b 1
)
echo PYTHON_OK >> run_status.txt

set "WORK=E:\luan an\ve lai UAV - ANSYS\APDL boom SOLSH190"
set "ANS="
if defined AWP_ROOT231 if exist "%AWP_ROOT231%\ansys\bin\winx64\ANSYS231.exe" set "ANS=%AWP_ROOT231%\ansys\bin\winx64\ANSYS231.exe"
if not defined ANS if exist "C:\Program Files\ANSYS Inc\v231\ansys\bin\winx64\ANSYS231.exe" set "ANS=C:\Program Files\ANSYS Inc\v231\ansys\bin\winx64\ANSYS231.exe"
if not defined ANS if exist "C:\Program Files\ANSYS Inc\v231\ansys\bin\winx64\MAPDL.exe" set "ANS=C:\Program Files\ANSYS Inc\v231\ansys\bin\winx64\MAPDL.exe"
if not defined ANS (
  echo LOI_KHONG_TIM_THAY_ANSYS >> run_status.txt
  echo AWP_ROOT231=%AWP_ROOT231% >> run_status.txt
  echo Khong tim thay ANSYS231.exe
  pause
  exit /b 1
)
echo ANSYS=%ANS% >> run_status.txt

echo [2/2] Chay ANSYS batch trong "%WORK%" ...
cd /d "%WORK%"
del /q boom_SOLSH190_results.txt boom_SOLSH190_curves.txt boom_SOLSH190_shapes.txt boom_out.txt 2>nul
"%ANS%" -b -i APDL_for_boom_SOLSH190.inp -o boom_out.txt
echo ANSYS_EXIT=%errorlevel% >> "%~dp0run_status.txt"
copy /y boom_SOLSH190_results.txt "%~dp0" >nul 2>&1
copy /y boom_SOLSH190_curves.txt "%~dp0" >nul 2>&1
copy /y boom_SOLSH190_shapes.txt "%~dp0" >nul 2>&1
copy /y boom_out.txt "%~dp0" >nul 2>&1
echo XONG %date% %time% >> "%~dp0run_status.txt"
echo Xong.
