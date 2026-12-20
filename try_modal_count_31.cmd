@echo off
setlocal
chcp 65001 >nul
pushd "%~dp0"

if not exist build\bell.exe (
    echo ERROR: build\bell.exe not found.
    echo First run: build.cmd
    popd
    exit /b 1
)
if not exist audio\modal_count_31 mkdir audio\modal_count_31

 echo.
echo ============================================================
echo BellOptimizer - 20 / 40 / 60 modes, fixed 31-node mesh
echo No mesh refinement; same geometry and impact parameters.
echo ============================================================
echo.

for %%M in (20 40 60) do (
    echo Synthesizing %%M modes...
    build\bell.exe synth-contact bells\best_geometry.json --output audio\modal_count_31\modes%%M_peak.wav --mesh-nodes 31 --thickness-layers 1 --modal-max-modes %%M --max-azimuthal-harmonic 8 --strike-height 0.72 --strike-azimuth-deg 0 --listener-polar-deg 30 --listener-azimuth-deg 0 --striker-mass 0.045 --striker-velocity 1.2 --hertz-stiffness 2e7 --contact-step 2e-6 --contact-duration 0.025 --t60 5 --duration 6 --sample-rate 48000 --normalization peak
    if errorlevel 1 goto failed
)

echo.
echo SUCCESS: 20, 40 and 60 mode audio files have been generated.
echo Output folder: audio\modal_count_31\
echo These peak-normalized WAV files are for listening, not absolute-level comparison.
echo For raw levels, run try_modal_count_31_raw.cmd separately.
popd
endlocal
exit /b 0

:failed
echo.
echo ERROR: synthesis failed. Read the error above.
popd
endlocal
exit /b 1
