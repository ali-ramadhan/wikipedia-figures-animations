# Inertia–gravity wave

Figures and animations for the Wikipedia article
[Inertia–gravity wave](https://en.wikipedia.org/wiki/Inertia%E2%80%93gravity_wave), in plain Julia on the CPU.

- `parcel_oscillations.jl`: the lead animation, *Buoyancy oscillation, inertial oscillation, and inertia–gravity wave*
  on Commons. Water in a rotating, stratified tank is displaced vertically, horizontally, and at an angle, as one parcel
  (top row) and as the plane wave that its motion belongs to (bottom row), from the exact linear solution. It also
  writes a still at 0.6 of an inertial period.
- `dispersion.jl`: *Inertia–gravity wave dispersion, speeds, and energy partition* on Commons. The frequency, the
  phase and group speeds, and the ratio of kinetic to potential energy of inertia–gravity waves in a rotating layer of
  fluid, against the horizontal wavenumber on a logarithmic axis.
- `plotting.jl`: the colors and theme shared by the figures and the animations, and `save_figure` and
  `save_animation`, which write them to the output directory.
- `video_encoding.jl`: records the animations without loss, then encodes them for Wikimedia Commons as AV1 in WebM,
  from `arakawa-grids`. It calls the system's `ffmpeg`, which must include the SVT-AV1 encoder (libsvtav1).

```sh
julia --project parcel_oscillations.jl
julia --project dispersion.jl
```

Outputs go to `output/`, which git ignores, unless `OUTPUT_DIRECTORY` names another directory.

## Set-ups

- **Lead animation:** a Boussinesq fluid with buoyancy frequency $N = 3f$, where $f$ is the Coriolis parameter,
  displaced (a) vertically, a buoyancy oscillation at $\omega = N$; (b) horizontally, an inertial oscillation at
  $\omega = f$; and (c) at $\vartheta = 52.2°$ from the vertical, an inertia–gravity wave at
  $\omega^2 = N^2 \cos^2\vartheta + f^2 \sin^2\vartheta = 4f^2$ (Vallis 2017, eqs. 7.127 and 7.138). Each wave has
  five parcels a quarter of a wavelength apart across its crests, with a wavelength of 0.8 of the tank's width. In one
  inertial period, $2\pi/f$, the parcels go around 3, 1, and 2 times, so the animation loops; the video shows two loops
  of 8 s at 25 frames per second, at 3000 × 2492 px.
- **Dispersion:** the linear shallow-water equations on an $f$-plane, whose inertia–gravity waves have
  $\omega^2 = f^2 + gHK^2$ (Gill 1982, eq. 8.2.7), with $K$ the horizontal wavenumber. Frequencies are in units of $f$,
  speeds in units of $c = \sqrt{gH}$, and $K$ from 0.1 to 10 in units of $1/L_\text{R}$, where $L_\text{R} = c/f$ is the
  Rossby radius of deformation. The phase and group speeds multiply to $c^2$ (Gill 1982, eq. 7.3.8), and the ratio
  of kinetic to potential energy is $1 + 2/(KL_\text{R})^2$ (Gill 1982, eq. 8.3.5). The faint line at $KL_\text{R} = 1$
  marks where rotation and gravity contribute equally to $\omega^2$.

## What the lead animation shows

- **The view turns with the table,** as in the $f$-plane equations, so the tanks stand still and rotation shows only
  as the Coriolis force on parcels that move relative to the table. The arrow on each table gives its sense,
  counterclockwise seen from above, as in the Northern Hemisphere, so the parcels turn clockwise. In each turn of the
  table, a parcel goes twice around its inertial circle (Cushman-Roisin & Beckers 2011, p. 48).
- **Only (c) carries energy.** The crests move across themselves (black arrow), and the energy travels along them at
  the group velocity (green arrow), upward while the crests move down. The group velocity is zero when $\omega = N$ or
  $\omega = f$ (Vallis 2017, eq. 7.141), so the crests in (a) and (b) move but carry no energy.
- **$N/f$ is about 100** in the ocean and atmosphere (Gill 1982, p. 248), so $N = 3f$ is far from realistic; it keeps
  all three motions in one loop.
- **Text** is about 10 px high at the width of the lead image in the article, about 340 px, and lies outside the
  tanks, with a legend for the arrows. The 3-D axes overlap by negative gaps, since each fits the box of its limits,
  whose corners stick out well beyond the tank.

## References

Cushman-Roisin, B. & Beckers, J.-M. (2011). *Introduction to Geophysical Fluid Dynamics: Physical and Numerical
Aspects*, 2nd ed. Academic Press. [doi:10.1016/C2009-0-00052-X](https://doi.org/10.1016/C2009-0-00052-X)

Gill, A. E. (1982). *Atmosphere–Ocean Dynamics*. Academic Press.
[doi:10.1016/S0074-6142(08)X6002-4](https://doi.org/10.1016/S0074-6142(08)X6002-4)

Vallis, G. K. (2017). *Atmospheric and Oceanic Fluid Dynamics: Fundamentals and Large-Scale Circulation*, 2nd ed.
Cambridge University Press. [doi:10.1017/9781107588417](https://doi.org/10.1017/9781107588417)
