# Arma la entrega de Windows y no deja nada más: compila en una carpeta propia y temporal, reúne los
# ejecutables, comprueba que arrancan y borra la carpeta, también si algo falla o se pulsa Ctrl+C.
#
#   build.ps1              compila aparte y borra los intermediarios
#   build.ps1 -Conservar   compila en native\target y no borra nada
#
# Necesita el objetivo x86_64-pc-windows-msvc y, para el instalador, Inno Setup 6.
# CHEMUSON_TEMPORAL dice dónde crear la carpeta temporal; si no, la del usuario.
# **No se ha ejecutado**: se escribió sin un Windows donde probarlo.
param([switch]$Conservar)
$ErrorActionPreference = "Stop"
$raiz = (Resolve-Path (Join-Path $PSScriptRoot "..\..")).Path
$marca = ".entrega-de-chemuson"
$triple = "x86_64-pc-windows-msvc"
$sala = $null
$cerrojo = $null
$antes = $env:CARGO_TARGET_DIR
$incremental = $env:CARGO_INCREMENTAL
Push-Location $raiz
try {
  # La versión del producto, de donde vive: el manifiesto del taller.
  $version = (Select-String -Path "Cargo.toml" -Pattern '^version *= *"(.*)"').Matches[0].Groups[1].Value
  if ($Conservar) {
    $compilacion = if ($antes) { $antes } else { Join-Path $raiz "target" }
  } else {
    $base = if ($env:CHEMUSON_TEMPORAL) { $env:CHEMUSON_TEMPORAL } else { Join-Path $env:LOCALAPPDATA "Temp" }
    New-Item -ItemType Directory -Force -Path $base | Out-Null
    # Una que quedara a medias. Sólo si lleva nuestra marca y nadie la tiene abierta.
    Get-ChildItem $base -Directory -Filter "chemuson-entrega.*" | ForEach-Object {
      $suya = Join-Path $_.FullName $marca
      if (Test-Path $suya) {
        try {
          [IO.File]::Open($suya, "Open", "ReadWrite", "None").Dispose()
          Write-Host "borro una compilación de entrega abandonada: $($_.FullName)"
          Remove-Item -Recurse -Force -LiteralPath $_.FullName
        } catch [IO.IOException] { }
      }
    }
    $sala = Join-Path $base ("chemuson-entrega." + [guid]::NewGuid().ToString("N").Substring(0, 8))
    New-Item -ItemType Directory -Path $sala | Out-Null
    $cerrojo = [IO.File]::Open((Join-Path $sala $marca), "CreateNew", "ReadWrite", "None")
    $compilacion = Join-Path $sala "target"
  }
  $env:CARGO_TARGET_DIR = $compilacion
  $env:CARGO_INCREMENTAL = "0"
  cargo build --release --locked -p chemuson-desktop -p chemuson-cli --target $triple
  if ($LASTEXITCODE -ne 0) { throw "la compilación falló" }

  # Carpeta portátil: se puede llevar en una memoria, sin instalar.
  $dist = Join-Path $raiz "dist"
  $nombre = "chemuson-$version-windows-x86_64"
  $nueva = Join-Path $dist ".preparando-$nombre"
  if (Test-Path $nueva) { Remove-Item -Recurse -Force -LiteralPath $nueva }
  New-Item -ItemType Directory -Force -Path $nueva | Out-Null
  foreach ($programa in "chemuson-desktop.exe", "chemuson-cli.exe") {
    Copy-Item (Join-Path $compilacion "$triple\release\$programa") $nueva -Force
  }
  Copy-Item (Join-Path $raiz "..\LICENSE") $nueva -Force
  "ChemUSON $version. Para abrirlo: chemuson-desktop.exe. Sin ventana: chemuson-cli.exe. No necesita instalar nada." |
    Set-Content (Join-Path $nueva "LEEME.txt")

  # La temporal se borra antes de comprobar: la entrega tiene que funcionar sin ella.
  if ($sala) {
    $cerrojo.Dispose(); $cerrojo = $null
    Remove-Item -Recurse -Force -LiteralPath $sala; $sala = $null
  }
  $dicho = & (Join-Path $nueva "chemuson-cli.exe") --version
  if ($LASTEXITCODE -ne 0 -or -not "$dicho".Contains($version)) { throw "chemuson-cli no dice ${version}: $dicho" }
  $dicho = & (Join-Path $nueva "chemuson-cli.exe") name --smiles CCO
  if ($LASTEXITCODE -ne 0 -or -not "$dicho".Contains('"ethanol"')) { throw "chemuson-cli no nombra el etanol: $dicho" }

  $portatil = Join-Path $dist $nombre
  if (Test-Path $portatil) { Remove-Item -Recurse -Force -LiteralPath $portatil }
  Move-Item $nueva $portatil
  Compress-Archive -Path "$portatil\*" -DestinationPath "$portatil.zip" -Force
  # El instalador la busca por un nombre sin versión.
  $destino = Join-Path $dist "windows"
  New-Item -ItemType Directory -Force -Path $destino | Out-Null
  Copy-Item "$portatil\chemuson-desktop.exe" $destino -Force
  Write-Host "portátil en $portatil.zip"

  $inno = "${env:ProgramFiles(x86)}\Inno Setup 6\ISCC.exe"
  if (Test-Path $inno) {
    & $inno "packaging\windows\chemuson.iss" /DVersion="$version" /O"$dist"
    if ($LASTEXITCODE -ne 0) { throw "el instalador falló" }
  } else {
    Write-Host "sin Inno Setup: no se hace el instalador"
  }
} finally {
  $env:CARGO_TARGET_DIR = $antes
  $env:CARGO_INCREMENTAL = $incremental
  if ($cerrojo) { $cerrojo.Dispose() }
  if ($sala -and (Test-Path $sala)) { Remove-Item -Recurse -Force -LiteralPath $sala -ErrorAction Continue }
  Pop-Location
}
