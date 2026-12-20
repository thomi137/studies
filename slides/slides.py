#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
rutschen.py — „Wer kommt am schnellsten unten an?"
===================================================

Simuliert die vier Rutschen aus dem Bilderrätsel und animiert das Rennen.

  1  Gerade Rutsche (schiefe Ebene)
  2  Rollenrutsche, Profil = Zykloide (Brachistochrone), gleiche Endpunkte wie 1
  3  Rutsche mit Mulde und Buckel ("Sprungschanze")
  4  Spiralrutsche (Helix)

Alle starten auf derselben Höhe H und enden auf z = 0 (im Bild sind die
Höhen leicht verschieden – hier fair normiert).

Physik
------
Die Person ist ein Massenpunkt auf einer Raumkurve r(s)
(s = Bogenlänge, T = dr/ds Einheitstangente, κ⃗ = dT/ds Krümmungsvektor).

Aus  m a⃗ = N⃗ + m g⃗  mit  a⃗ = s̈ T + ṡ² κ⃗  folgt

    Bahngleichung:     s̈ = g⃗·T − sgn(ṡ)·μ|N⃗|/m − (k_L + k_R)·ṡ²
    Zwangskraft/Masse: N⃗/m = ṡ² κ⃗ − (g⃗ − (g⃗·T) T)

* Coulomb-Reibung  F_R = μ|N⃗|.  In der Spirale wächst |N⃗| mit ṡ²/R
  → die Reibung wächst quadratisch mit v → Grenzgeschwindigkeit.
* Luftwiderstand   k_L = ½ ρ c_w A / m
* Rollen (Rutsche 2): Jede ruhende Rolle (dünnwandiges Rohr, I = m_r r²)
  wird durch Gleitreibung auf ω = v/r beschleunigt. Dabei bekommt sie
  ½Iω² und es wird nochmals genau so viel in Wärme umgesetzt (das klassische
  „Förderband"-Resultat). Pro Rolle ΔE = Iω² = m_r v², bei Rollenabstand d:
        F_Rollen = m_r v² / d     →     k_R = m_r / (m d)
  Statt μ wirkt nur die kleine Lagerreibung μ_Lager.
* Abheben (Rutschen 1–3, ebene Kurven): Wird N⃗·n̂ < 0 (n̂ = Flächennormale
  nach oben), müsste die Rutsche ziehen → die Person fliegt ballistisch,
  bis sie die Bahn wieder trifft. Beim Aufsetzen geht die Normalkomponente
  der Geschwindigkeit verloren (vollständig inelastischer Stoss).

Integration: symplektisches Euler-Verfahren, Δt = 1e-4 s.

Szenarien
---------
* ideal:  μ = 0, keine Luft, keine Rollenverluste → Brachistochrone (2) gewinnt
* real:   μ = 0.2 (Jeans auf Edelstahl), Luft, Alu-Rollen → anderes Ergebnis

Aufruf
------
    python3 rutschen.py                        # rutschen.gif + rutschen_vergleich.png
    python3 rutschen.py --anzeigen             # interaktives Fenster statt Dateien
    python3 rutschen.py --mu 0.3 --zeitlupe 2  # halbe Geschwindigkeit
    python3 rutschen.py --keine-rollen         # Rutsche 2 als normale Gleitbahn
    python3 rutschen.py --nur-tabelle          # nur rechnen, Tabelle ausgeben

Benötigt: numpy, matplotlib, pillow (für GIF).
"""

import argparse
import math
from dataclasses import dataclass

import numpy as np

G = 9.81          # Erdbeschleunigung [m/s²]
H = 6.0           # Starthöhe [m]
L12 = 3.5         # horizontale Länge von Rutsche 1 und 2 [m]
R_SPIRALE = 0.9   # Radius der Spirale [m]
WINDUNGEN = 2.25  # Windungen der Spirale

# Rutsche 3: Neigungswinkel θ(s) in Grad an Stützstellen s [m]
# (positiv = abwärts). Steiler Start, Mulde, Gegenanstieg, Kuppe, gerade Strecke.
KNOTEN_3 = [(0.0, 55), (0.6, 55), (1.2, -20), (1.4, -20), (2.0, 62)]


# --------------------------------------------------------------------------
# Parameter
# --------------------------------------------------------------------------
@dataclass
class Param:
    name: str
    mu: float = 0.2          # Gleitreibung
    mu_lager: float = 0.02   # Lagerreibung der Rollen
    k_luft: float = 0.0      # ½ ρ c_w A / m   [1/m]
    k_rollen: float = 0.0    # m_r / (m d)     [1/m]
    rollen: bool = True      # Rutsche 2 als Rollenbahn?


# --------------------------------------------------------------------------
# Geometrie
# --------------------------------------------------------------------------
def glaetten(a, w):
    """Gleitender Mittelwert über w Punkte (spaltenweise), Ränder konstant fortgesetzt."""
    pad = w // 2
    ap = np.pad(a, ((pad, pad), (0, 0)), mode="edge")
    ker = np.ones(w) / w
    return np.column_stack([np.convolve(ap[:, k], ker, mode="valid") for k in range(a.shape[1])])


def theta_glatt(s, knoten):
    """θ(s) [rad] aus Knoten (s_i, θ_i [°]), dazwischen Kosinus-Übergang (θ stetig diff'bar
    → Krümmung stetig, keine Knicke)."""
    ks = np.array([k[0] for k in knoten])
    kt = np.radians([k[1] for k in knoten])
    th = np.full_like(s, kt[-1])
    th[s <= ks[0]] = kt[0]
    for i in range(len(ks) - 1):
        m = (s >= ks[i]) & (s < ks[i + 1])
        u = (s[m] - ks[i]) / (ks[i + 1] - ks[i])
        th[m] = kt[i] + (kt[i + 1] - kt[i]) * (0.5 - 0.5 * np.cos(np.pi * u))
    return th


def bisektion(f, a, b, tol=1e-12):
    fa = f(a)
    for _ in range(200):
        m = 0.5 * (a + b)
        fm = f(m)
        if (fm > 0) == (fa > 0):
            a, fa = m, fm
        else:
            b = m
        if b - a < tol:
            break
    return 0.5 * (a + b)


class Bahn:
    """Raumkurve, nach Bogenlänge gleichmässig abgetastet, mit Tangente T und Krümmung κ⃗."""
    DS = 0.002  # Abtastung [m]

    def __init__(self, nr, name, punkte, farbe, eben=True, rollen=False):
        self.nr, self.name, self.farbe = nr, name, farbe
        self.eben, self.rollen = eben, rollen
        d = np.linalg.norm(np.diff(punkte, axis=0), axis=1)
        s0 = np.concatenate([[0.0], np.cumsum(d)])
        self.L = s0[-1]
        self.n = int(self.L / self.DS) + 1
        self.ds = self.L / (self.n - 1)
        self.s = np.linspace(0.0, self.L, self.n)
        self.r = np.column_stack([np.interp(self.s, s0, punkte[:, k]) for k in range(3)])
        T = np.gradient(self.r, self.ds, axis=0)
        T /= np.linalg.norm(T, axis=1)[:, None]
        self.T = T
        self.K = glaetten(np.gradient(T, self.ds, axis=0), 15)
        self.rx = self.r[:, 0]  # für ebene Bahnen monoton → z(x), s(x)

    def lokal(self, s):
        u = s / self.ds
        if u <= 0:
            i, f = 0, 0.0
        elif u >= self.n - 1:
            i, f = self.n - 2, 1.0
        else:
            i = int(u)
            f = u - i
        r = self.r[i] + (self.r[i + 1] - self.r[i]) * f
        T = self.T[i] + (self.T[i + 1] - self.T[i]) * f
        K = self.K[i] + (self.K[i + 1] - self.K[i]) * f
        return r, T, K


def baue_rutschen():
    N = 200_001
    z0 = np.zeros(N)

    # 1 – schiefe Ebene
    x = np.linspace(0, L12, N)
    p1 = np.column_stack([x, z0, H - H * x / L12])

    # 2 – Zykloide durch (0,H) und (L12,0):  x = R(φ − sin φ),  z = H − R(1 − cos φ)
    phi_e = bisektion(lambda p: (p - math.sin(p)) / (1 - math.cos(p)) - L12 / H, 1e-6, 2 * math.pi - 1e-6)
    R = H / (1 - math.cos(phi_e))
    ph = np.linspace(0, phi_e, N)
    p2 = np.column_stack([R * (ph - np.sin(ph)), z0, H - R * (1 - np.cos(ph))])

    # 3 – über den Neigungswinkel θ(s) definiert, bis z = 0
    s = np.linspace(0, 25, 500_001)
    dss = s[1] - s[0]
    th = theta_glatt(s, KNOTEN_3)
    x3 = np.concatenate([[0], np.cumsum(np.cos(th[:-1])) * dss])
    z3 = H - np.concatenate([[0], np.cumsum(np.sin(th[:-1])) * dss])
    ende = int(np.argmax(z3 <= 0)) + 1
    p3 = np.column_stack([x3[:ende], np.zeros(ende), z3[:ende]])
    p3[-1, 2] = 0.0

    # 4 – Helix
    phi = np.linspace(0, 2 * math.pi * WINDUNGEN, N)
    p4 = np.column_stack([R_SPIRALE * np.sin(phi), -R_SPIRALE * np.cos(phi), H * (1 - phi / phi[-1])])

    return [
        Bahn(1, "Gerade", p1, "#e0a800"),
        Bahn(2, "Rollen-Zykloide", p2, "#2e8b3a", rollen=True),
        Bahn(3, "Mulde + Buckel", p3, "#1f5fbf"),
        Bahn(4, "Spirale", p4, "#c62828", eben=False),
    ]


# --------------------------------------------------------------------------
# Simulation
# --------------------------------------------------------------------------
def simuliere(bahn, p, dt=1e-4, v0=0.3, t_max=20.0, speicher_dt=1 / 240):
    gvec = np.array([0.0, 0.0, -G])
    rollenbahn = bahn.rollen and p.rollen
    mu = p.mu_lager if rollenbahn else p.mu
    k_r = p.k_rollen if rollenbahn else 0.0

    t, s, v = 0.0, 0.0, v0
    flug = False
    x = z = vx = vz = 0.0
    steck = 0.0
    ankunft, status = None, "unten"
    abheben, landungen = [], []
    rec_t, rec_p, rec_v = [], [], []
    naechste = 0.0

    while t < t_max:
        if not flug:
            r, T, K = bahn.lokal(s)
            gt = -G * T[2]                       # g⃗·T
            F = v * v * K - (gvec - gt * T)      # N⃗/m
            if bahn.eben:
                n_up = np.array([-T[2], 0.0, T[0]])
                Fn = float(F @ n_up)
                if Fn < 0 and v > 0.05:          # Rutsche müsste ziehen → Abheben
                    flug = True
                    x, z, vx, vz = r[0], r[2], v * T[0], v * T[2]
                    abheben.append((x, z))
                    continue
                N = abs(Fn)
            else:
                N = math.sqrt(float(F @ F))

            haft = mu * N
            if abs(v) > 1e-9:
                v_neu = v + (gt - math.copysign(haft + (k_r + p.k_luft) * v * v, v)) * dt
                if v_neu * v < 0:                # Reibung bremst bis zum Stillstand
                    v_neu = 0.0
            elif abs(gt) <= haft:
                v_neu = 0.0                      # Haftreibung hält
            else:
                v_neu = (gt - math.copysign(haft, gt)) * dt
            v = v_neu
            s += v * dt
            steck = steck + dt if v == 0.0 else 0.0
            pos, tempo = r, abs(v)
            if s >= bahn.L:
                ankunft = t + dt
            elif s < 0:
                status = "rutscht zurück"
            elif steck > 1.0:
                status = "bleibt stecken"
        else:
            sp = math.hypot(vx, vz)
            vx += -p.k_luft * sp * vx * dt
            vz += (-G - p.k_luft * sp * vz) * dt
            x += vx * dt
            z += vz * dt
            pos, tempo = np.array([x, 0.0, z]), sp
            if x >= bahn.rx[-1]:
                if z <= 0:
                    ankunft = t + dt
            else:
                zc = np.interp(x, bahn.rx, bahn.r[:, 2])
                if z <= zc:                       # Aufsetzen
                    s = float(np.interp(x, bahn.rx, bahn.s))
                    _, T, _ = bahn.lokal(s)
                    v = vx * T[0] + vz * T[2]
                    vn = abs(-vx * T[2] + vz * T[0])
                    landungen.append((x, zc, vn))
                    flug = False
        t += dt
        if t >= naechste or ankunft is not None or status != "unten":
            rec_t.append(t)
            rec_p.append(bahn.r[-1] if ankunft is not None and not flug else pos)
            rec_v.append(tempo)
            naechste += speicher_dt
        if ankunft is not None or status != "unten":
            break
    else:
        status = "Zeitlimit"

    if ankunft is None and status == "unten":
        status = "Zeitlimit"
    return dict(t=np.array(rec_t), p=np.array(rec_p), v=np.array(rec_v),
                ankunft=ankunft, status=status if ankunft is None else "unten",
                abheben=abheben, landungen=landungen, bahn=bahn)


def rangliste(res):
    zeiten = [(r["ankunft"], r["bahn"].nr) for r in res if r["ankunft"] is not None]
    return [nr for _, nr in sorted(zeiten)]


def tabelle(bahnen, res_i, res_r, p_real):
    print()
    print(f"Szenario real: μ = {p_real.mu}, μ_Lager = {p_real.mu_lager}, "
          f"k_Luft = {p_real.k_luft:.4f}/m, k_Rollen = {p_real.k_rollen:.4f}/m, "
          f"Rollen {'an' if p_real.rollen else 'aus'}")
    print()
    print("| Nr | Rutsche          | Bahnlänge | t ideal  | t real   | v_end real | Bemerkung |")
    print("|----|------------------|-----------|----------|----------|------------|-----------|")
    for b, ri, rr in zip(bahnen, res_i, res_r):
        fi = f"{ri['ankunft']:.2f} s" if ri["ankunft"] else ri["status"]
        fr = f"{rr['ankunft']:.2f} s" if rr["ankunft"] else rr["status"]
        ve = f"{rr['v'][-1]:.1f} m/s" if rr["ankunft"] else "–"
        bem = []
        for lab, r in (("real", rr), ("ideal", ri)):
            if not r["abheben"]:
                continue
            if r["p"][-1, 0] > b.rx[-1] + 1e-3:
                weite = r["p"][-1, 0] - b.rx[-1]
                bem.append(f"{lab}: springt ab, landet {weite:.2f} m hinter dem Rutschenende")
            else:
                vmax = max((l[2] for l in r["landungen"]), default=0.0)
                bem.append(f"{lab}: hebt ab, Aufprall v_n = {vmax:.1f} m/s")
        if b.rollen and p_real.rollen:
            bem.append("Rollen fressen Energie")
        print(f"| {b.nr:<2} | {b.name:<16} | {b.L:6.2f} m  | {fi:<8} | {fr:<8} | {ve:<10} | {'; '.join(bem) or '–'} |")
    print()
    for name, res in (("ideal", res_i), ("real ", res_r)):
        print(f"Rangliste {name}: " + "  >  ".join(f"Rutsche {n}" for n in rangliste(res)))
    print()


# --------------------------------------------------------------------------
# Darstellung
# --------------------------------------------------------------------------
def zeichne_bahn(ax, b):
    x, y, z = b.r[:, 0], b.r[:, 1], b.r[:, 2]
    if b.eben:
        ax.plot(x, z, color="#888", lw=4, solid_capstyle="round", zorder=1)
        ax.plot(x, z, color="#cfd4da", lw=2, zorder=2)
    else:
        ax.plot([0, 0], [0, H + 0.3], color="#999", lw=7, zorder=0)  # Mast
        hinten = np.where(y > 0, z, np.nan)
        vorne = np.where(y <= 0, z, np.nan)
        ax.plot(x, hinten, color="#bbb", lw=2, ls="--", zorder=0.5)
        ax.plot(x, vorne, color="#888", lw=4, zorder=1)
        ax.plot(x, vorne, color="#cfd4da", lw=2, zorder=2)
    x0, z0 = b.r[0, 0], b.r[0, 2]
    ax.plot([x0 - 0.35, x0 + 0.05], [z0, z0], color="#555", lw=3)  # Plattform
    ax.axhline(0, color="#4a8f3c", lw=2, zorder=0)


def position(res, t):
    tt = res["t"]
    if t >= tt[-1]:
        return res["p"][-1]
    return np.array([np.interp(t, tt, res["p"][:, k]) for k in range(3)])


def animiere(bahnen, res_i, res_r, datei, zeitlupe=1.0, fps=25, anzeigen=False):
    import matplotlib
    if not anzeigen:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter

    breiten = [max(b.r[:, 0].max(), rr["p"][:, 0].max(), ri["p"][:, 0].max()) - b.r[:, 0].min() + 0.9
               for b, ri, rr in zip(bahnen, res_i, res_r)]
    fig = plt.figure(figsize=(15, 9.2))
    gs = fig.add_gridspec(2, 4, height_ratios=[2.4, 1], width_ratios=breiten,
                          hspace=0.28, wspace=0.12, left=0.04, right=0.98, top=0.88, bottom=0.07)
    axes = [fig.add_subplot(gs[0, i]) for i in range(4)]
    axv = fig.add_subplot(gs[1, :])
    titel = fig.suptitle("", fontsize=17, fontweight="bold")
    fig.text(0.5, 0.925, "● real (Reibung, Luft, Rollen)     ○ ideal (reibungsfrei)",
             ha="center", fontsize=11, color="#444")

    punkte_r, punkte_i, spuren, infos = [], [], [], []
    for ax, b, ri, rr in zip(axes, bahnen, res_i, res_r):
        zeichne_bahn(ax, b)
        xmax = max(b.r[:, 0].max(), rr["p"][:, 0].max(), ri["p"][:, 0].max())
        ax.set_xlim(b.r[:, 0].min() - 0.5, xmax + 0.4)
        ax.set_ylim(-0.3, H + 0.9)
        ax.set_aspect("equal", adjustable="box")
        ax.set_title(f"{b.nr}: {b.name}", color=b.farbe, fontweight="bold")
        ax.set_xticks([])
        if b.nr != 1:
            ax.set_yticks([])
        else:
            ax.set_ylabel("Höhe [m]")
        for (xa, za) in rr["abheben"][:1]:
            ax.annotate("hebt ab!", (xa, za), (xa + 0.5, za + 0.4), fontsize=9, color=b.farbe,
                        arrowprops=dict(arrowstyle="->", color=b.farbe))
        pr, = ax.plot([], [], "o", ms=13, color=b.farbe, mec="k", zorder=5)
        pi, = ax.plot([], [], "o", ms=13, mfc="none", mec=b.farbe, mew=2, zorder=4)
        sp, = ax.plot([], [], "-", color=b.farbe, lw=2, alpha=0.6, zorder=3)
        inf = ax.text(0.5, 0.97, "", transform=ax.transAxes, ha="center", va="top", fontsize=10)
        punkte_r.append(pr); punkte_i.append(pi); spuren.append(sp); infos.append(inf)

    t_ende = max(max(r["t"][-1] for r in res_r), max(r["t"][-1] for r in res_i))
    linien = []
    for b, ri, rr in zip(bahnen, res_i, res_r):
        axv.plot(rr["t"], rr["v"], color=b.farbe, alpha=0.2, lw=2)
        axv.plot(ri["t"], ri["v"], color=b.farbe, alpha=0.2, lw=1.5, ls="--")
        lr, = axv.plot([], [], color=b.farbe, lw=2.5, label=f"{b.nr}: {b.name}")
        li, = axv.plot([], [], color=b.farbe, lw=1.5, ls="--")
        linien.append((lr, li))
    cursor = axv.axvline(0, color="k", lw=1)
    axv.set_xlim(0, t_ende * 1.02)
    axv.set_ylim(0, max(max(r["v"].max() for r in res_i), max(r["v"].max() for r in res_r)) * 1.1)
    axv.set_xlabel("Zeit t [s]")
    axv.set_ylabel("Tempo |v| [m/s]")
    axv.grid(alpha=0.3)
    axv.legend(loc="upper left", ncol=4, fontsize=9, title="durchgezogen = real, gestrichelt = ideal")

    platz_r, platz_i = rangliste(res_r), rangliste(res_i)
    halten = 2.5
    n_frames = int((t_ende * zeitlupe + halten) * fps) + 1

    def frame(k):
        t = min(k / fps / zeitlupe, t_ende)
        titel.set_text(f"Wer kommt am schnellsten unten an?    t = {t:5.2f} s")
        for i, (b, ri, rr) in enumerate(zip(bahnen, res_i, res_r)):
            p = position(rr, t)
            q = position(ri, t)
            punkte_r[i].set_data([p[0]], [p[2]])
            punkte_i[i].set_data([q[0]], [q[2]])
            m = (rr["t"] <= t) & (rr["t"] >= t - 0.4)
            spuren[i].set_data(rr["p"][m, 0], rr["p"][m, 2])
            zeilen = []
            for lab, r, plaetze in (("real", rr, platz_r), ("ideal", ri, platz_i)):
                if r["ankunft"] is not None and t >= r["ankunft"]:
                    zeilen.append(f"{lab}: {r['ankunft']:.2f} s  (Platz {plaetze.index(b.nr) + 1})")
                elif r["ankunft"] is None and t >= r["t"][-1]:
                    zeilen.append(f"{lab}: {r['status']}")
            infos[i].set_text("\n".join(zeilen))
            lr, li = linien[i]
            m1 = rr["t"] <= t
            lr.set_data(rr["t"][m1], rr["v"][m1])
            m2 = ri["t"] <= t
            li.set_data(ri["t"][m2], ri["v"][m2])
        cursor.set_xdata([t, t])
        return []

    anim = FuncAnimation(fig, frame, frames=n_frames, interval=1000 / fps, blit=False)
    if anzeigen:
        plt.show()
    else:
        anim.save(datei, writer=PillowWriter(fps=fps), dpi=72)
        print(f"Animation gespeichert: {datei}")
    plt.close(fig)


def vergleichsbild(bahnen, res_i, res_r, datei, anzeigen=False):
    import matplotlib
    if not anzeigen:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(14, 5.5), gridspec_kw=dict(width_ratios=[1, 1.4]))
    idx = np.arange(len(bahnen))
    w = 0.38
    for k, (lab, res, alpha) in enumerate((("ideal (reibungsfrei)", res_i, 0.45), ("real", res_r, 1.0))):
        hoehen = [r["ankunft"] if r["ankunft"] else 0 for r in res]
        balken = a1.bar(idx + (k - 0.5) * w, hoehen, w, color=[b.farbe for b in bahnen],
                        alpha=alpha, edgecolor="k", label=lab, hatch=None if k else "//")
        for rect, r in zip(balken, res):
            txt = f"{r['ankunft']:.2f}" if r["ankunft"] else r["status"]
            a1.text(rect.get_x() + rect.get_width() / 2, rect.get_height() + 0.05, txt,
                    ha="center", fontsize=9)
    a1.set_xticks(idx, [f"{b.nr}\n{b.name}" for b in bahnen])
    a1.set_ylabel("Fahrzeit [s]")
    a1.set_title("Fahrzeit bis unten")
    a1.legend()
    a1.grid(axis="y", alpha=0.3)

    for b, ri, rr in zip(bahnen, res_i, res_r):
        a2.plot(rr["t"], rr["v"], color=b.farbe, lw=2.2, label=f"{b.nr}: {b.name} (real)")
        a2.plot(ri["t"], ri["v"], color=b.farbe, lw=1.3, ls="--")
    a2.set_xlabel("Zeit t [s]")
    a2.set_ylabel("Tempo |v| [m/s]")
    a2.set_title("Tempo über Zeit (gestrichelt = ideal)")
    a2.grid(alpha=0.3)
    a2.legend(fontsize=9)
    fig.tight_layout()
    if anzeigen:
        plt.show()
    else:
        fig.savefig(datei, dpi=110)
        print(f"Vergleichsbild gespeichert: {datei}")
    plt.close(fig)


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Rutschen-Rennen: Simulation und Animation")
    ap.add_argument("--mu", type=float, default=0.2, help="Gleitreibungszahl (Standard 0.2)")
    ap.add_argument("--mu-lager", type=float, default=0.02, help="Lagerreibung der Rollen")
    ap.add_argument("--masse", type=float, default=50.0, help="Masse der Person [kg]")
    ap.add_argument("--rollen-masse", type=float, default=0.35, help="Masse einer Rolle [kg]")
    ap.add_argument("--rollen-abstand", type=float, default=0.08, help="Rollenabstand [m]")
    ap.add_argument("--cwA", type=float, default=0.4, help="c_w·A der Person [m²]")
    ap.add_argument("--keine-rollen", action="store_true", help="Rutsche 2 als normale Gleitbahn")
    ap.add_argument("--zeitlupe", type=float, default=1.0, help="Zeitdehnung der Animation (2 = halbe Geschw.)")
    ap.add_argument("--fps", type=int, default=25)
    ap.add_argument("--gif", default="rutschen.gif")
    ap.add_argument("--png", default="rutschen_vergleich.png")
    ap.add_argument("--anzeigen", action="store_true", help="Fenster statt Dateien")
    ap.add_argument("--nur-tabelle", action="store_true")
    a = ap.parse_args()

    p_ideal = Param("ideal", mu=0.0, mu_lager=0.0, k_luft=0.0, k_rollen=0.0, rollen=not a.keine_rollen)
    p_real = Param("real", mu=a.mu, mu_lager=a.mu_lager,
                   k_luft=0.5 * 1.2 * a.cwA / a.masse,
                   k_rollen=a.rollen_masse / (a.masse * a.rollen_abstand),
                   rollen=not a.keine_rollen)

    print("Baue Rutschen …")
    bahnen = baue_rutschen()
    print("Simuliere …")
    res_i = [simuliere(b, p_ideal) for b in bahnen]
    res_r = [simuliere(b, p_real) for b in bahnen]
    tabelle(bahnen, res_i, res_r, p_real)

    if a.nur_tabelle:
        return
    vergleichsbild(bahnen, res_i, res_r, a.png, a.anzeigen)
    animiere(bahnen, res_i, res_r, a.gif, a.zeitlupe, a.fps, a.anzeigen)


if __name__ == "__main__":
    main()
