@echo off
setlocal
set PORT=8077
set DIR=%~dp0
cd /d %DIR%

netstat -ano | findstr ":%PORT% " | findstr "LISTENING" >nul 2>&1
if %errorlevel% == 0 (
    echo Server already running on port %PORT%
) else (
    echo Checking dependencies...
    python -c "import uvicorn,fastapi,pyarrow,h5py,pandas" 2>nul || python -m pip install -r requirements.txt
    echo Starting perturb-screener...
    start /min "" cmd /c "cd /d %DIR% && python -m uvicorn backend.app:app --port %PORT%"
    timeout /t 3 /nobreak >nul
)

set CHROME=
for %%P in (
    "%ProgramFiles%\Google\Chrome\Application\chrome.exe"
    "%ProgramFiles(x86)%\Google\Chrome\Application\chrome.exe"
    "%LocalAppData%\Google\Chrome\Application\chrome.exe"
) do (
    if exist %%P set CHROME=%%P
)

if defined CHROME (
    start "" %CHROME% --app="http://localhost:%PORT%/"
) else (
    start "" "http://localhost:%PORT%/"
)

endlocal
