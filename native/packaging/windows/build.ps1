# Arma la entrega de Windows. Necesita el objetivo x86_64-pc-windows-msvc y,
# para el instalador, Inno Setup 6.
$ErrorActionPreference = "Stop"
$raiz = Resolve-Path (Join-Path $PSScriptRoot "..\..")
Set-Location $raiz
cargo build --release -p chemuson-desktop --target x86_64-pc-windows-msvc
$destino = Join-Path $raiz "dist\windows"
New-Item -ItemType Directory -Force -Path $destino | Out-Null
Copy-Item "target\x86_64-pc-windows-msvc\release\chemuson-desktop.exe" $destino -Force
Write-Host "programa en $destino"

# La versión del producto, de donde vive: el manifiesto del taller.
$version = (Select-String -Path "Cargo.toml" -Pattern '^version *= *"(.*)"').Matches[0].Groups[1].Value

# Carpeta portátil: se puede llevar en una memoria, sin instalar.
$portatil = Join-Path $raiz "dist\chemuson-$version-windows-x86_64"
New-Item -ItemType Directory -Force -Path $portatil | Out-Null
Copy-Item "$destino\chemuson-desktop.exe" $portatil -Force
"ChemUSON $version. Para abrirlo: chemuson-desktop.exe. No necesita instalar nada." |
  Set-Content (Join-Path $portatil "LEEME.txt")
Compress-Archive -Path "$portatil\*" -DestinationPath "$portatil.zip" -Force
Write-Host "portátil en $portatil.zip"

$inno = "${env:ProgramFiles(x86)}\Inno Setup 6\ISCC.exe"
if (Test-Path $inno) {
  & $inno "packaging\windows\chemuson.iss" /DVersion="$version" /O"$raiz\dist"
} else {
  Write-Host "sin Inno Setup: no se hace el instalador"
}
