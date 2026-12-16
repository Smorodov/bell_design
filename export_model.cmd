@echo off
setlocal

rem Export a bell geometry JSON file to a VRML 2.0 model.
rem Usage: export_model.cmd [geometry.json] [output.wrl] [max_polygons]

set "ROOT=%~dp0"
pushd "%ROOT%"
set "GEOMETRY=%~1"
set "OUTPUT=%~2"
set "MAX_POLYGONS=%~3"

if not defined GEOMETRY set "GEOMETRY=%ROOT%bells\best_geometry.json"
if not defined OUTPUT set "OUTPUT=%ROOT%models\best_geometry.wrl"
if not defined MAX_POLYGONS set "MAX_POLYGONS=200000"

if not exist "%GEOMETRY%" (
  echo ERROR: Geometry file not found:
  echo   "%GEOMETRY%"
  echo.
  echo Usage: export_model.cmd [geometry.json] [output.wrl] [max_polygons]
  popd
  endlocal & exit /b 2
)

if not exist "%ROOT%build\bell.exe" (
  echo bell.exe was not found. Building the project first...
  call "%ROOT%build.cmd"
  if errorlevel 1 goto build_failed
)

for %%D in ("%OUTPUT%") do if not exist "%%~dpD" mkdir "%%~dpD"

echo Exporting bell model...
echo   Geometry: "%GEOMETRY%"
echo   Output:   "%OUTPUT%"
echo   Polygon limit: %MAX_POLYGONS%
echo.

call "%ROOT%bell.cmd" export-wrl "%GEOMETRY%" --output "%OUTPUT%" --max-polygons "%MAX_POLYGONS%"
set "RC=%ERRORLEVEL%"
if not "%RC%"=="0" (
  echo.
  echo ERROR: VRML export failed with exit code %RC%.
  popd
  endlocal & exit /b %RC%
)

echo.
echo Export completed successfully.
echo Model: "%OUTPUT%"
popd
endlocal & exit /b 0

:build_failed
echo ERROR: Build failed.
popd
endlocal & exit /b 1
