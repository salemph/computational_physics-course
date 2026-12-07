import os
_LEC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # lecture_codes/ (portable, no absolute paths)
import math, sys
sys.path.insert(0,os.path.join(_LEC, 'code'))
from plotstyle import plt, C, INK2, save
import matplotlib.patches as P
fig, axs = plt.subplots(1, 2, figsize=(8.4, 4.0))
for k, ax in enumerate(axs):
    ax.set_aspect('equal'); ax.grid(False)
    ax.set_xlim(-112, 112); ax.set_ylim(-20, 112)
    for R in (25, 50, 100):
        ax.add_patch(P.Arc((0, 0), 2*R, 2*R, theta1=0, theta2=180, color=INK2, lw=0.6, ls=':'))
    for R in (25, 50, 100):
        for th in (0, 45, 90, 135, 180):
            x, y = R*math.cos(math.radians(th)), R*math.sin(math.radians(th))
            ax.add_patch(P.Circle((x, y), 2.0*1.6, color=C[2], zorder=3))
    for th in (0, 45, 90, 135, 180):
        x, y = 104*math.cos(math.radians(th)), 104*math.sin(math.radians(th))
        ax.text(x, y + (6 if th in (0, 180) else 4), f'{th}°', ha='center', fontsize=7, color=INK2)
    for R in (25, 50, 100):
        ax.text(R*math.cos(math.radians(67)), R*math.sin(math.radians(67)), f'{R} cm', fontsize=7, color=INK2, rotation=-23)
    ax.set_xlabel('x [cm]'); ax.set_ylabel('y [cm]')
a = axs[0]
a.add_patch(P.Rectangle((-15, -15), 30, 30, color='#cfe3fb', ec=C[0], lw=1.2))
a.add_patch(P.Rectangle((15, -15), 5, 30, color='#b0b0b0', ec='#555555', lw=1.2))
a.plot(0, 0, '*', color=C[1], ms=11, zorder=4)
a.text(-14, -12, 'PE', fontsize=8); a.text(14.5, -19, 'Pb', fontsize=8)
a.set_title('A: Cf-252 in PE block + 5 cm Pb')
b = axs[1]
b.add_patch(P.Circle((0, 0), 8.7407, color='#fde2cf', ec=C[1], lw=1.2))
b.text(-6, -4, 'HEU', fontsize=7)
b.set_title('B: Godiva sphere (R = 8.7407 cm) in vacuum')
b.text(20, -14, 'He-3 detectors, r = 2 cm (enlarged)', fontsize=7, color=INK2)
save(fig, 'prod_geometry')
