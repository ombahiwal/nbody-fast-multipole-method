import math
import sys

def parse_vectors(path):
    rows = {}
    with open(path) as f:
        in_vec = False
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith("SAMPLES_VEC"):
                in_vec = True
                continue
            if not in_vec:
                continue
            parts = line.split()
            if len(parts) < 10:
                continue
            try:
                target = int(parts[0])
                ax_fmm = float(parts[4])
                ay_fmm = float(parts[5])
                az_fmm = float(parts[6])
            except Exception:
                continue
            rows[target] = (ax_fmm, ay_fmm, az_fmm)
    return rows


def compare(a, b):
    diffs = []
    max_abs = 0.0
    for key, va in a.items():
        if key not in b:
            continue
        vb = b[key]
        dx = va[0] - vb[0]
        dy = va[1] - vb[1]
        dz = va[2] - vb[2]
        diffs.append(dx)
        diffs.append(dy)
        diffs.append(dz)
        max_abs = max(max_abs, abs(dx), abs(dy), abs(dz))
    if not diffs:
        return 0.0, 0.0, 0
    rms = math.sqrt(sum(d * d for d in diffs) / len(diffs))
    return rms, max_abs, len(diffs) // 3


if len(sys.argv) != 3:
    print("usage: compare_regression.py <new_dump> <baseline_dump>")
    sys.exit(1)

new = parse_vectors(sys.argv[1])
base = parse_vectors(sys.argv[2])

rms, mx, count = compare(new, base)
print(f"Targets compared: {count}")
print(f"Vector RMS diff: {rms:.6e}")
print(f"Vector max abs diff: {mx:.6e}")
