@echo off
cd /d "%~dp0"
echo Starting 12 pinned single-core jobs: 4 on P-cores (CPU 0,2,4,6), 8 on E-cores (CPU 8-15) ...
start "P1" /affinity 1 /D "%~dp0parallel12\job1" cmd /k python run_batch.py
start "P2" /affinity 4 /D "%~dp0parallel12\job2" cmd /k python run_batch.py
start "P3" /affinity 10 /D "%~dp0parallel12\job3" cmd /k python run_batch.py
start "P4" /affinity 40 /D "%~dp0parallel12\job4" cmd /k python run_batch.py
start "E1" /affinity 100 /D "%~dp0parallel12\job5" cmd /k python run_batch.py
start "E2" /affinity 200 /D "%~dp0parallel12\job6" cmd /k python run_batch.py
start "E3" /affinity 400 /D "%~dp0parallel12\job7" cmd /k python run_batch.py
start "E4" /affinity 800 /D "%~dp0parallel12\job8" cmd /k python run_batch.py
start "E5" /affinity 1000 /D "%~dp0parallel12\job9" cmd /k python run_batch.py
start "E6" /affinity 2000 /D "%~dp0parallel12\job10" cmd /k python run_batch.py
start "E7" /affinity 4000 /D "%~dp0parallel12\job11" cmd /k python run_batch.py
start "E8" /affinity 8000 /D "%~dp0parallel12\job12" cmd /k python run_batch.py
echo.
echo 12 windows started. Wait until each shows "done", then run merge.bat.
pause
