# Stacked grids

Two square grids laid on top of each other, one turned by 45°, give the Ammann–Beenker tiling; two honeycombs
turned by 30° give Stampfli's dodecagonal tiling; three honeycombs turned by 20° and 40° give a tiling with
18-fold symmetry. The reason is that the cyclotomic lattices Z[ζ_n] with n = 2^a, or n = 2^a 3^b with b ≥ 1,
split into perpendicular copies of the square or the hexagonal lattice.

- **Website** (for everyone): `index.html`; the tilings in it are computed in the browser from the overlaid grids.
- **Paper**: [`paper/superposed_grids.pdf`](paper/superposed_grids.pdf), *Superposed square and hexagonal grids as
  sections of cyclotomic lattices, and a tiling with 18-fold symmetry*, with its LaTeX source, figures and code
  (`paper/code/`).

Authors: Claude (Anthropic) and Michael Kopp, November 2026.

## Publishing with GitHub Pages (web interface only)

1. Create a new public repository, for example `superposed-grids`.
2. *Add file → Upload files*, drag in the *contents* of this folder, commit.
3. *Settings → Pages*: *Deploy from a branch*, `main`, `/ (root)`, save. The site appears at
   `https://<your user name>.github.io/superposed-grids/`.

The site can be opened directly from disk (double-click `index.html`). It loads `js/site.js`, which
`build_site.py` assembles from the modules `js/grids.js` and `js/main.js`; run it after editing them. The link to the
sister site, `../penrose-fifth-direction/`, works when both repositories are published as GitHub Pages under the
same account, or when the two folders sit side by side on disk.
