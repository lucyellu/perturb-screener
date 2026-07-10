# Launch the perturb-screener extract tool.
# Usage:  right-click > Run with PowerShell   (or)   ./run.ps1
$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot

Write-Host "perturb-screener - starting local server..." -ForegroundColor Cyan
Write-Host "Open http://localhost:8077 in your browser once it's up." -ForegroundColor Yellow

# Open the browser shortly after the server boots.
Start-Job { Start-Sleep 3; Start-Process "http://localhost:8077" } | Out-Null

python -m uvicorn backend.app:app --port 8077
