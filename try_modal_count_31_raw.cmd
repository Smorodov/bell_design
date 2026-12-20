@echo off
setlocal
chcp 65001 >nul
pushd "%~dp0"
if not exist build\bell.exe (
    echo ERROR: build\bell.exe not found. First run build.cmd
    popd
    exit /b 1
)
if not exist audio\modal_count_31 mkdir audio\modal_count_31
for %%M in (20 40 60) do (
    echo Synthesizing raw float32 output for %%M modes...
    build\bell.exe synth-contact bells\best_geometry.json --output audio\modal_count_31\modes%%M_raw.wav --mesh-nodes 31 --thickness-layers 1 --modal-max-modes %%M --max-azimuthal-harmonic 8 --strike-height 0.72 --strike-azimuth-deg 0 --listener-polar-deg 30 --listener-azimuth-deg 0 --striker-mass 0.045 --striker-velocity 1.2 --hertz-stiffness 2e7 --contact-step 2e-6 --contact-duration 0.025 --t60 5 --duration 6 --sample-rate 48000 --normalization none
    if errorlevel 1 goto failed
)
echo SUCCESS: raw float32 WAV files generated.
echo They are acoustic proxy levels, not calibrated SPL.
popd
endlocal
exit /b 0
:failed
echo ERROR: synthesis failed.
popd
endlocal
exit /b 1
