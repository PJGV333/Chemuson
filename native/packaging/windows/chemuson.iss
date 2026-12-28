; Instalador de ChemUSON para Windows. Se arma con Inno Setup 6 sobre la
; carpeta que deja packaging/windows/build.ps1.
#define Nombre "ChemUSON"
; La versión no se escribe aquí: la pasa build.ps1 con /DVersion=…, sacada
; de Cargo.toml, que es donde vive la versión del producto. Si no llega,
; esto no se arma: un instalador que anuncie una versión distinta de la del
; programa que lleva dentro es peor que no tener instalador.
#ifndef Version
  #error Falta /DVersion=... — arma el instalador con packaging/windows/build.ps1
#endif
#define Ejecutable "chemuson-desktop.exe"

[Setup]
AppId={{7A1C0E52-6F3B-4A6D-9D59-9C2B1E7E4C10}
AppName={#Nombre}
AppVersion={#Version}
AppPublisher=ChemUSON
DefaultDirName={autopf}\{#Nombre}
DefaultGroupName={#Nombre}
OutputBaseFilename=chemuson-{#Version}-windows-x86_64
Compression=lzma2/max
SolidCompression=yes
WizardStyle=modern
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
PrivilegesRequiredOverridesAllowed=dialog
UninstallDisplayIcon={app}\{#Ejecutable}

[Languages]
Name: "es"; MessagesFile: "compiler:Languages\Spanish.isl"
Name: "en"; MessagesFile: "compiler:Default.isl"

[Files]
Source: "..\..\dist\windows\{#Ejecutable}"; DestDir: "{app}"; Flags: ignoreversion

[Icons]
Name: "{group}\{#Nombre}"; Filename: "{app}\{#Ejecutable}"
Name: "{autodesktop}\{#Nombre}"; Filename: "{app}\{#Ejecutable}"; Tasks: desktopicon

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"

[Registry]
Root: HKA; Subkey: "Software\Classes\.cmsn"; ValueType: string; ValueName: ""; ValueData: "ChemUSON.Documento"; Flags: uninsdeletevalue
Root: HKA; Subkey: "Software\Classes\ChemUSON.Documento"; ValueType: string; ValueName: ""; ValueData: "Documento de ChemUSON"; Flags: uninsdeletekey
Root: HKA; Subkey: "Software\Classes\ChemUSON.Documento\DefaultIcon"; ValueType: string; ValueName: ""; ValueData: "{app}\{#Ejecutable},0"
Root: HKA; Subkey: "Software\Classes\ChemUSON.Documento\shell\open\command"; ValueType: string; ValueName: ""; ValueData: """{app}\{#Ejecutable}"" ""%1"""

[Run]
Filename: "{app}\{#Ejecutable}"; Description: "{cm:LaunchProgram,{#Nombre}}"; Flags: nowait postinstall skipifsilent
