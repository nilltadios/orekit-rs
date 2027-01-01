#!/usr/bin/env python3
"""Makes the folder of data that the recorded tests use, from the test resources of Orekit (Apache License 2.0): tools/make_test_data.py <orekit> <folder>

orekit-data itself says nothing about a licence, so nothing of it is used. The files have its names and formats, but what goes beyond the resources is made
up by rule: earlier or later days again with other dates, planets of 2007 in other years, invented small coefficients of high degree. Good for comparing two
programs, not for the real Earth."""
import datetime as D, hashlib, os, re, shutil, struct, sys

resources, out = os.path.join(os.path.expanduser(sys.argv[1]), "src/test/resources"), sys.argv[2]
MJD = D.date(1858, 11, 17)

def read(name): return open(os.path.join(resources, name), encoding="latin-1", newline="").read()
def write(name, content):
    path = os.path.join(out, name)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, "wb").write(content if isinstance(content, bytes) else content.encode("latin-1"))
def day(mjd): return MJD + D.timedelta(mjd)
def invented(*key): return int.from_bytes(hashlib.sha256(repr(key).encode()).digest()[:4], "big") / 2**31 - 1

write("tai-utc.dat", "".join(l + "\n" for l in read("USNO/tai-utc.dat").splitlines() if "=JD" in l))
write("itrf-versions.conf", read("itrf-jump/itrf-versions.conf"))

def there(k, n): k %= 2 * n; return k if k < n else 2 * n - 1 - k

# Earth orientation from 1985: after 2018 the two years before again, backwards and forwards in turn, so that nothing jumps and no leap second is among them
lines = {int(l[7:12]): l.rstrip() for l in read("earth/finals2000A.all").splitlines() if l[7:12].strip()}
from_, last = (D.date(2017, 1, 2) - MJD).days, (D.date(2018, 12, 31) - MJD).days
eop = []
for mjd in range((D.date(1985, 1, 1) - MJD).days, (D.date(2028, 1, 1) - MJD).days):
    d = day(mjd)
    eop.append(f"{d.year % 100:02d}{d.month:2d}{d.day:2d} {mjd:5d}" + lines[mjd if mjd <= last else from_ + there(mjd - from_, last - from_ + 1)][12:])
write("Earth-Orientation-Parameters/IAU-2000/finals2000A.all", "\n".join(eop) + "\n")
write("Earth-Orientation-Parameters/IAU-1980/finals.all", "\n".join(eop) + "\n")

# space weather from 1990: after 2019 that of eleven years earlier
text = read("atmosphere/SpaceWeather-All-v1.2_snapshot_20200224.txt").replace("\r", "")
head, rest = text.split("NUM_OBSERVED_POINTS", 1)
observed = {D.date(*map(int, l[:10].split())): l for l in rest.split("BEGIN OBSERVED\n")[1].split("END OBSERVED")[0].splitlines()}
d, rows = D.date(1990, 1, 1), []
while d < D.date(2028, 1, 1):
    rows.append(d.strftime("%Y %m %d") + observed[d if d.year < 2020 else d - D.timedelta(4018)][10:])
    d += D.timedelta(1)
def later(n, monthly):
    found, d = [], D.date(2028, 1, 1)
    while len(found) < n:
        found.append(d.strftime("%Y %m %d") + observed[d - D.timedelta(4018 * 2)][10:])
        d = (d.replace(day=1) + D.timedelta(32)).replace(day=1) if monthly else d + D.timedelta(1)
    return found
def section(name, rows, more=""): return f"NUM_{name}_POINTS {len(rows)}\n{more}BEGIN {name}\n" + "".join(r + "\n" for r in rows) + f"END {name}\n\n"
fit = [re.sub(r"^....", lambda m: str(int(m[0]) + 8), l) for l in text.split("BEGIN MONTHLY_FIT\n")[1].split("END MONTHLY_FIT")[0].splitlines()]
write("CSSI-Space-Weather-Data/SpaceWeather-All-v1.2.txt", head + section("OBSERVED", rows) + section("DAILY_PREDICTED", later(45, False)) + section("MONTHLY_PREDICTED", [])
      + section("MONTHLY_FIT", [l for l in fit if l[:7] > "2028 02"], "MONTHLY_FIT_TYPE  CSSI Vallado_2014_10\n"))

# indices of Jacchia-Bowman from 1997, forwards and backwards in turn
for name, source, comment in [("SOLFSMY.TXT", "SOLFSMY_trunc.txt", "#"), ("DTCFILE.TXT", "DTCFILE_trunc.TXT", "#")]:
    all_lines = read("atmosphere/" + source).splitlines()
    data = [l for l in all_lines if l.strip() and not l.startswith("#")][:-1]
    made = [l for l in all_lines if l.startswith("#")]
    d, k = D.date(1997, 1, 1), 0
    while d < D.date(2028, 1, 1):
        l, year = data[there(k, len(data))], (d - D.date(d.year, 1, 1)).days + 1
        if name[0] == "S": made.append(f"  {d.year} {year:3d}   {(d - MJD).days + 2400001:7d}.0" + l[22:])
        else: made.append(f"DTC {d.year} {year:3d}" + l[12:])
        d += D.timedelta(1); k += 1
    write("Space-Environment-Data/" + name, "\n".join(made) + "\n")
write("MSAFE/jan2011f10.txt", read("atmosphere/Jan2011F10.txt"))
write("MSAFE/apr2021f10_prd.txt", read("atmosphere/Jan2011F10.txt"))
write("MSAFE/dec2010f10.txt", read("atmosphere/Dec2010F10.txt"))

# the planets of 2007 again and again from 1989 to 2061
eph = read("2007/unxp0007.440").encode("latin-1")
SIZE, STEP = 8144, 32.0
records = [eph[k:k + SIZE] for k in range(2 * SIZE, len(eph), SIZE)]
# eleven records are 352 days: once in a while one more keeps the seasons
first, end, made = 2447536.5 + 32 * 0, 2474000.5, []
start = struct.unpack("<d", records[0][:8])[0]
first = start - STEP * round((start - first) / STEP)
t = first
while t < end:
    phase = (t - start) % 365.25
    made.append(struct.pack("<2d", t, t + STEP) + records[min(int(phase / STEP), len(records) - 1)][16:])
    t += STEP
header = bytearray(eph[:2 * SIZE])
struct.pack_into("<2d", header, 2652, first, t)
write("DE-440-ephemerides/lnxp1990.440", bytes(header) + b"".join(made))

# gravity field up to degree 120
text = read("potential/icgem-format/eigen-6s-truncated").replace("\r", "").rstrip("\n")
text = re.sub(r"(max_degree\s+)\d+", r"\g<1>120", text)
more = ["%-4s %4d %4d %18.11e %18.11e %10.4e %10.4e" % ("gfc", n, m, 1e-5 / n**2 * invented("c", n, m), 0 if m == 0 else 1e-5 / n**2 * invented("s", n, m), 1e-12, 1e-12) for n in range(21, 121) for m in range(n + 1)]
write("Potential/eigen-6s.gfc", text + "\n" + "\n".join(more) + "\n")

# ocean tides up to degree 30
text = "".join(l + "\n" for l in read("tides/fes2004_Cnm-Snm-8x8.dat").splitlines() if l and l[0] != "#").rstrip("\n")
waves = list(dict.fromkeys(l[:12] for l in text.splitlines() if re.match(r"[ \d]{3}\.\d{3} ", l)))
has = {(l[:12], *map(int, l[12:].split()[:2])) for l in text.splitlines() if l[:12] in waves}
# all degrees and orders of a wave, since a wave with gaps gives no numbers
rows = [w + "%4d%4d" % (n, m) + "".join("%10.5f" % (0.5 * invented(w, n, m, k) / n) for k in range(2)) + "  " + "".join("%10.5f" % (0.5 * invented(w, n, m, k) / n) for k in (2, 3))
        for w in waves for n in range(1, 31) for m in range(n + 1) if (w, n, m) not in has]
write("fes2004_Cnm-Snm.dat", text + "\n" + "\n".join(rows) + "\n")
