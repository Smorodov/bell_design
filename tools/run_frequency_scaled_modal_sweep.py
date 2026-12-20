#!/usr/bin/env python3
"""Run contact-synthesis sweeps with frequency ceilings expressed as multiples of f0.

The geometry must already be optimized for the bell being studied. This tool does
not scale geometry or substitute target-profile JSON for a geometry file.
"""
import argparse
import pathlib
import subprocess
import sys


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--geometry", required=True, help="optimized best_geometry.json")
    parser.add_argument("--reference-frequency-hz", required=True, type=float,
                        help="profile's reference/prime frequency f0 in Hz")
    parser.add_argument("--case", required=True, help="short output folder label, e.g. orthodox_440")
    parser.add_argument("--factors", nargs="+", type=float, default=[2.0, 3.0, 4.0, 6.0],
                        help="frequency ceilings as multiples of f0 (default: 2 3 4 6)")
    parser.add_argument("--max-modes", type=int, default=120,
                        help="hard modal cap per run (20..512; default: 120)")
    parser.add_argument("--mesh-nodes", type=int, default=31)
    parser.add_argument("--sample-rate", type=int, default=48000)
    parser.add_argument("--normalization", choices=["peak", "none"], default="none")
    parser.add_argument("--exe", default="build/bell.exe", help="BellOptimizer executable")
    args = parser.parse_args()

    root = pathlib.Path(__file__).resolve().parents[1]
    geometry = pathlib.Path(args.geometry)
    if not geometry.is_absolute():
        geometry = (root / geometry).resolve()
    exe = pathlib.Path(args.exe)
    if not exe.is_absolute():
        exe = (root / exe).resolve()
    if not geometry.is_file():
        parser.error(f"geometry file not found: {geometry}")
    if not exe.is_file():
        parser.error(f"executable not found: {exe}; run build.cmd first")
    if args.reference_frequency_hz <= 0 or not (20 <= args.max_modes <= 512):
        parser.error("reference frequency must be positive and max-modes must be 20..512")
    if args.mesh_nodes < 11 or args.mesh_nodes > 101:
        parser.error("mesh-nodes must be 11..101")
    if any(f <= 0 for f in args.factors):
        parser.error("all frequency multipliers must be positive")

    out_dir = root / "audio" / "frequency_scaled" / args.case
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"Case: {args.case}; f0={args.reference_frequency_hz:g} Hz")
    print(f"Geometry: {geometry}")
    print(f"Fixed mesh: {args.mesh_nodes} nodes; thickness layers: 1")
    print("Only the requested modal frequency ceiling changes between runs.")

    for factor in args.factors:
        ceiling = args.reference_frequency_hz * factor
        tag = (f"x{factor:g}").replace(".", "p")
        wav = out_dir / f"{tag}_{ceiling:.1f}Hz.wav"
        cmd = [str(exe), "synth-contact", str(geometry), "--output", str(wav),
               "--mesh-nodes", str(args.mesh_nodes), "--thickness-layers", "1",
               "--modal-max-modes", str(args.max_modes),
               "--modal-max-frequency-hz", f"{ceiling:.9g}",
               "--max-azimuthal-harmonic", "8", "--strike-height", "0.72",
               "--strike-azimuth-deg", "0", "--listener-polar-deg", "30",
               "--listener-azimuth-deg", "0", "--striker-mass", "0.045",
               "--striker-velocity", "1.2", "--hertz-stiffness", "2e7",
               "--contact-step", "2e-6", "--contact-duration", "0.025",
               "--t60", "5", "--duration", "6", "--sample-rate", str(args.sample_rate),
               "--normalization", args.normalization]
        print(f"\nRunning ceiling {factor:g} x f0 = {ceiling:.1f} Hz")
        result = subprocess.run(cmd, cwd=root, text=True, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT)
        log = out_dir / f"{tag}.log"
        log.write_text(result.stdout, encoding="utf-8")
        print(result.stdout)
        if result.returncode != 0 or not wav.is_file():
            print(f"FAILED; see {log}", file=sys.stderr)
            return result.returncode or 1
        print(f"Created: {wav.relative_to(root)}")

    print(f"\nCompleted. Logs and WAV files: {out_dir}")
    if args.normalization == "none":
        print("Raw float32 proxy levels are not calibrated SPL.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
