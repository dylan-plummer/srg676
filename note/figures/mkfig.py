"""Write note/figures/fig_dirs.tikz: the three pairs of directions on F_5^2, one panel per pair.
Point (u,v) is drawn at (u,v) with coordinates in {-2,...,2}; filled points form the kernel of l_i^+, open points
the kernel of l_i^-, and thin spokes join them to 0.  Okabe-Ito colors (pA, pB, pC defined in the note)."""
from pathlib import Path
HERE = Path(__file__).resolve().parent
COL = ['pA', 'pB', 'pC']
forms = [((1, 0), (0, 1)), ((1, 1), (1, 4)), ((1, 2), (1, 3))]
names = [('u', 'v'), ('u+v', 'u-v'), ('u+2v', 'u-2v')]
ell = lambda f, z: (f[0] * z[0] + f[1] * z[1]) % 5
out = [r'\begin{tikzpicture}[x=5.2mm,y=5.2mm]']
for i, (fp, fm) in enumerate(forms):
    ox = 7.2 * i
    for u in range(-2, 3):
        for v in range(-2, 3):
            z = (u % 5, v % 5)
            if z == (0, 0):
                continue
            if ell(fp, z) == 0 or ell(fm, z) == 0:
                out.append(rf'\draw[{COL[i]}!55,line width=0.5pt] ({ox},0) -- ({ox + u},{v});')
    for u in range(-2, 3):
        for v in range(-2, 3):
            z = (u % 5, v % 5); x = ox + u
            if z == (0, 0):
                out.append(rf'\fill[black] ({x},{v}) circle (2.2pt);')
            elif ell(fp, z) == 0:
                out.append(rf'\fill[{COL[i]}] ({x},{v}) circle (3.4pt);')
            elif ell(fm, z) == 0:
                out.append(rf'\filldraw[fill=white,draw={COL[i]},line width=1.2pt] ({x},{v}) circle (2.9pt);')
            else:
                out.append(rf'\fill[black!22] ({x},{v}) circle (1.3pt);')
    a, b = names[i]
    out.append(rf'\node[font=\small] at ({ox},2.95) {{pair {i + 1}}};')
    out.append(rf'\fill[{COL[i]}] ({ox - 1.3},-3.0) circle (3.4pt);')
    out.append(rf'\node[anchor=west,font=\footnotesize] at ({ox - 1.05},-3.0) {{${a}=0$}};')
    out.append(rf'\filldraw[fill=white,draw={COL[i]},line width=1.2pt] ({ox - 1.3},-3.75) circle (2.9pt);')
    out.append(rf'\node[anchor=west,font=\footnotesize] at ({ox - 1.05},-3.75) {{${b}=0$}};')
out.append(r'\end{tikzpicture}')
(HERE / 'fig_dirs.tikz').write_text('\n'.join(out) + '\n')
for old in ('fig_H.tikz', 'fig_tourn.tikz'):
    (HERE / old).unlink(missing_ok=True)
print('wrote fig_dirs.tikz')
