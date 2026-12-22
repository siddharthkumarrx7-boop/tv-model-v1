"""
fit_tyre_ttc.py -- Magic Formula fits used for Values.m
Data : FSAE Tire Test Consortium (TTC) Round 6, Calspan; Hoosier 20.5x6.0-13 R25B, 6 in rim
       repo: https://github.com/shiliu520/Formula-SAE-Tire-Test-Data
       run 2  (B1654run2_lat.mat)  cornering        -> lateral fit
       run 49 (B1654run49_lon.mat) drive/brake      -> longitudinal fit

Method
  1. keep samples at ~0 deg camber and ~83 kPa
  2. group by vertical load into four bins
  3. lateral      : independent least-squares fit of B, C, D, E in each bin
  4. longitudinal : (a) independent fit per bin  (shown for reference, erratic)
                    (b) shared C and E across loads, per-load B and mu (D = mu*Fz)  <- used
  Magic Formula: y = D*sin(C*atan(B*x - E*(B*x - atan(B*x))))
  x = slip angle [rad] (lateral) or slip ratio [-] (longitudinal)
Raw Calspan peak forces are NOT scaled here; grip_scale is applied later in Values.m.
"""
import os, urllib.request
import numpy as np, pandas as pd
import scipy.io as sio
from scipy.optimize import least_squares
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = 'https://raw.githubusercontent.com/shiliu520/Formula-SAE-Tire-Test-Data/main/'
FILES = {'lat': 'B1654run2_lat.mat', 'lon': 'B1654run49_lon.mat'}
BINS  = [(150, 350), (500, 800), (900, 1250), (1300, 1800)]     # vertical-load bins [N]
OUT   = os.path.dirname(os.path.abspath(__file__))

for f in FILES.values():
    if not os.path.exists(os.path.join(OUT, f)):
        print('downloading', f)
        urllib.request.urlretrieve(BASE + f, os.path.join(OUT, f))

def mf(B, C, D, E, x):
    return D*np.sin(C*np.arctan(B*x - E*(B*x - np.arctan(B*x))))

def load(kind, p_tol):
    d = sio.loadmat(os.path.join(OUT, FILES[kind]))
    g = lambda k: d[k].ravel()
    print(f"{FILES[kind]}: {d['tireid'][0]} | V {g('V').min():.1f}-{g('V').max():.1f} km/h")
    IA, P, FZ = g('IA'), g('P'), -g('FZ')            # FZ stored negative in the files
    ok = (np.abs(IA) < 0.5) & (np.abs(P - 83) < p_tol)
    if kind == 'lat':
        return np.radians(g('SA')), -g('FY'), FZ, ok   # slip angle [rad], lateral force sign-flipped
    return g('SL'), g('FX'), FZ, ok

def bins_from(x, y, FZ, ok):
    out = []
    for lo, hi in BINS:
        k = ok & (FZ > lo) & (FZ < hi)
        xb, yb = x[k], y[k]
        if np.corrcoef(xb, yb)[0, 1] < 0: yb = -yb      # make force positive with positive slip
        out.append((xb, yb, FZ[k].mean(), int(k.sum())))
    return out

rows = []

# ---------------- lateral: independent fit per load bin ----------------
x, y, FZ, ok = load('lat', 4)
lat = bins_from(x, y, FZ, ok)
lat_fit = []
for xb, yb, fz, n in lat:
    r = least_squares(lambda p: mf(*p, xb) - yb, [10, 1.4, 1.5*fz, -0.5],
                      bounds=([1, 0.8, 0.5*fz, -5], [40, 2.5, 3*fz, 1]))
    B, C, D, E = r.x
    rmse = np.sqrt(np.mean(r.fun**2)); lat_fit.append((fz, B, C, D, E))
    rows.append(dict(axis='lateral', Fz=fz, B=B, C=C, D=D, E=E, mu_peak=D/fz, rmse_N=rmse, n=n))

# ---------------- longitudinal (a): independent per bin, for reference ----------------
x, y, FZ, ok = load('lon', 6)
lon = bins_from(x, y, FZ, ok)
for xb, yb, fz, n in lon:
    r = least_squares(lambda p: mf(*p, xb) - yb, [15, 1.6, 1.5*fz, 0.0],
                      bounds=([2, 0.8, 0.5*fz, -5], [60, 2.5, 3.5*fz, 1]))
    B, C, D, E = r.x
    rows.append(dict(axis='longitudinal_independent', Fz=fz, B=B, C=C, D=D, E=E, mu_peak=D/fz,
                     rmse_N=np.sqrt(np.mean(r.fun**2)), n=n))

# ---------------- longitudinal (b): shared C and E, per-load B and mu  (USED) ----------------
okw = ok & (FZ > 150) & (FZ < 1800)
lonS = bins_from(x, y, FZ, okw)
def resid(p):
    C, E = p[0], p[1]
    return np.concatenate([mf(p[2+2*i], C, p[3+2*i]*fz, E, xb) - yb for i, (xb, yb, fz, n) in enumerate(lonS)])
p0 = [1.5, 0.3] + [15, 2.0]*4
lb = [1.0, -1.0] + [3, 1.0]*4
ub = [2.5, 1.0] + [60, 3.5]*4
r = least_squares(resid, p0, bounds=(lb, ub))
C, E = r.x[:2]
lon_shared = []
for i, (xb, yb, fz, n) in enumerate(lonS):
    B, mu = r.x[2+2*i], r.x[3+2*i]
    rmse = np.sqrt(np.mean((mf(B, C, mu*fz, E, xb) - yb)**2)); lon_shared.append((fz, B, C, mu*fz, E))
    rows.append(dict(axis='longitudinal_shared_CE', Fz=fz, B=B, C=C, D=mu*fz, E=E, mu_peak=mu, rmse_N=rmse, n=n))

tab = pd.DataFrame(rows)
tab.to_csv(os.path.join(OUT, 'tyre_fit_coefficients.csv'), index=False)
pd.set_option('display.width', 160); pd.set_option('display.float_format', lambda v: f'{v:9.3f}')
print('\n', tab.to_string(index=False))

# ---------------- figure: data vs fit ----------------
fig, ax = plt.subplots(2, 4, figsize=(16, 7))
for j, ((xb, yb, fz, n), f) in enumerate(zip(lat, lat_fit)):
    xs = np.linspace(xb.min(), xb.max(), 300); a = ax[0, j]
    a.plot(np.degrees(xb), yb, '.', ms=1, alpha=.3); a.plot(np.degrees(xs), mf(*f[1:], xs), 'r')
    a.set_title(f'lateral, Fz = {fz:.0f} N'); a.set_xlabel('slip angle [deg]'); a.set_ylabel('Fy [N]')
for j, ((xb, yb, fz, n), f) in enumerate(zip(lonS, lon_shared)):
    xs = np.linspace(xb.min(), xb.max(), 300); a = ax[1, j]
    a.plot(xb, yb, '.', ms=1, alpha=.3); a.plot(xs, mf(*f[1:], xs), 'r')
    a.set_title(f'longitudinal (shared C,E), Fz = {fz:.0f} N'); a.set_xlabel('slip ratio'); a.set_ylabel('Fx [N]')
plt.tight_layout(); plt.savefig(os.path.join(OUT, 'tyre_fit_check.png'), dpi=110)
print('\nsaved tyre_fit_coefficients.csv and tyre_fit_check.png')
