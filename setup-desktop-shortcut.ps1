Add-Type -AssemblyName System.Drawing

$Dir      = $PSScriptRoot
$IconPath = Join-Path $Dir 'perturb-screener.ico'
$BatPath  = Join-Path $Dir 'launch-perturb-screener.bat'
$LinkName = 'Perturb Screener.lnk'
$LinkPath = Join-Path ([Environment]::GetFolderPath('Desktop')) $LinkName

# -- Draw 256x256 icon: a stylized volcano plot --------------------
$size = 256
$bmp  = New-Object System.Drawing.Bitmap $size, $size
$g    = [System.Drawing.Graphics]::FromImage($bmp)
$g.SmoothingMode = 'AntiAlias'

# rounded dark background with blue border
$bgRect = New-Object System.Drawing.Rectangle 4, 4, ($size - 8), ($size - 8)
$path = New-Object System.Drawing.Drawing2D.GraphicsPath
$r = 30
$path.AddArc($bgRect.X,            $bgRect.Y,             $r*2, $r*2, 180, 90)
$path.AddArc($bgRect.Right - $r*2, $bgRect.Y,             $r*2, $r*2, 270, 90)
$path.AddArc($bgRect.Right - $r*2, $bgRect.Bottom - $r*2, $r*2, $r*2, 0,   90)
$path.AddArc($bgRect.X,            $bgRect.Bottom - $r*2, $r*2, $r*2, 90,  90)
$path.CloseFigure()
$g.FillPath((New-Object System.Drawing.SolidBrush ([System.Drawing.Color]::FromArgb(255,11,15,21))), $path)
$g.DrawPath((New-Object System.Drawing.Pen ([System.Drawing.Color]::FromArgb(255,110,168,254), 6)), $path)

# faint baseline + center axis
$axis = New-Object System.Drawing.Pen ([System.Drawing.Color]::FromArgb(70,138,151,168), 3)
$g.DrawLine($axis, 40, 190, 216, 190)
$g.DrawLine($axis, 128, 60, 128, 190)

function Dot($x, $y, $rad, $col) {
    $b = New-Object System.Drawing.SolidBrush $col
    $g.FillEllipse($b, ($x - $rad), ($y - $rad), ($rad*2), ($rad*2))
    $b.Dispose()
}

$amber = [System.Drawing.Color]::FromArgb(255,240,162,75)
$teal  = [System.Drawing.Color]::FromArgb(255,56,194,201)
$grey  = [System.Drawing.Color]::FromArgb(150,138,151,168)
$pink  = [System.Drawing.Color]::FromArgb(255,255,94,168)

# grey non-significant cloud near the base center
foreach ($p in @(@(116,178),@(134,180),@(126,184),@(108,172),@(144,174),@(128,166))) { Dot $p[0] $p[1] 5 $grey }
# induced (up-right) amber wing
foreach ($p in @(@(152,150),@(170,126),@(150,170),@(182,148),@(164,104),@(196,120))) { Dot $p[0] $p[1] 9 $amber }
# repressed (up-left) teal wing
foreach ($p in @(@(104,150),@(86,126),@(106,170),@(74,148),@(92,104),@(60,120))) { Dot $p[0] $p[1] 9 $teal }
# the target itself, highest point
Dot 128 74 13 $pink

$g.Dispose()

# -- Wrap PNG into ICO ---------------------------------------------
$ms  = New-Object System.IO.MemoryStream
$bmp.Save($ms, [System.Drawing.Imaging.ImageFormat]::Png)
$png = $ms.ToArray(); $ms.Close(); $bmp.Dispose()

if (Test-Path $IconPath) { Remove-Item $IconPath -Force }
$fs = New-Object System.IO.FileStream $IconPath, 'Create'
$bw = New-Object System.IO.BinaryWriter $fs
$bw.Write([uint16]0); $bw.Write([uint16]1); $bw.Write([uint16]1)
$bw.Write([byte]0); $bw.Write([byte]0); $bw.Write([byte]0); $bw.Write([byte]0)
$bw.Write([uint16]1); $bw.Write([uint16]32)
$bw.Write([uint32]$png.Length); $bw.Write([uint32]22)
$bw.Write($png); $bw.Close(); $fs.Close()

# -- Build .lnk ----------------------------------------------------
$ws  = New-Object -ComObject WScript.Shell
$lnk = $ws.CreateShortcut($LinkPath)
$lnk.TargetPath       = $BatPath
$lnk.WorkingDirectory = $Dir
$lnk.IconLocation     = "$IconPath,0"
$lnk.Description      = 'Explore the CD4 T-cell perturbation atlas'
$lnk.WindowStyle      = 7
$lnk.Save()

Write-Host "[ok] Shortcut placed on Desktop: $LinkName"
