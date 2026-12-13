# Multimode nonlinear dynamics

This is my MATLAB toolkit for simulating nonlinear optical waves and studying them through the lens of statistical mechanics, which we call *optical thermodynamics*.

When you send light into a multimode nonlinear system at moderate power levels, more often than you might expect, the power spreads out among the modes into something that looks thermal. Most of what's here is about watching that happen and checking it against theory.

What you'll find:
- **A lattice builder**: an interactive editor for designing coupled-waveguide lattices, from a single chain to composite lattices with several sublattices. It's my favorite part!
- **Discrete NLSE (DNLSE) simulations** of those lattices, with mode statistics compared against microcanonical, canonical, and grand canonical (Rayleigh–Jeans) predictions.
- **Beam propagation (BPM)** codes for the continuous NLSE, in space (2D) and in time (1+1D).
- **Visualizers** for mode dynamics, conservation laws, statistics, and the geometry of phase space.

More is on the way: a multimode NLSE solver and Lugiato–Lefever codes (see [Coming soon](#coming-soon)). This is active research code, so things will keep changing.


## Getting started

1. Clone or download this repository.
2. In MATLAB, go to the folder containing this README and run `init_pkg`. It adds the package's functions and operators; no parent workspace is required.
3. Open any script in `MATLAB/Operators` and run it.

The scripts in `MATLAB/Operators` are starting points, in the sense that each one has its parameters near the top, with lots of alternatives (other lattices, other launch conditions, other structures) sitting right there commented out. Changing parameters and uncommenting things is a great way to get familiar. The defaults take anywhere from a few seconds to about a minute to run.

**Requirements.** So far, just MATLAB, with a desktop session for the interactive tools. I develop in R2026b, and I have tested most of the repo on versions dating back to R2024a. The microcanonical and canonical solvers normally use double precision. Some cases with severe numerical cancellation require Symbolic Math Toolbox.

## The lattice builder

```matlab
[H, B] = lattice_config(true);
```

This opens a full graphical editor for designing a lattice, then hands you its Hamiltonian `H`, ready to drop into a simulation.

**Designing a sublattice**

- **Start from a preset or from scratch.** Square, triangular, honeycomb, Lieb, ring, and the two-dimensional $J_x$ lattice (couplings proportional to $\sqrt{n(N-n)}$ along each axis, which gives an evenly spaced spectrum). Or pick Custom and place every site yourself.
- **Edit directly on the canvas.** Double-click to add a site, drag to move, right-click to delete, Shift-click or box-select to grab several at once, and Ctrl+Z to undo. Scroll to zoom and use the hand button to pan.
- **Couplings come from geometry.** Pick a distance law, a decay parameter $\gamma$, and a range cutoff, and every pair of sites gets its coupling automatically. With $q = d/d_{\min}$ (distance over the shortest site spacing), the laws are
  ```math
  \kappa_{\text{power}} = q^{-\gamma}, \qquad
  \kappa_{\text{exp}} = e^{-\gamma (q-1)}, \qquad
  \kappa_{\text{fiber}} = q^{-1/2}\, e^{-\gamma (q-1)}.
  ```
- **Override any coupling by hand.** Click an edge and set its magnitude and phase. Each direction is independent, so couplings don't have to be reciprocal. "Restore geometric couplings" puts everything back.
- **Detune individual sites.** Give nodes on-site detunings, with disorder sitting on top.
- **Disorder.** Several common forms of disorder are supported, namely Anderson, coupling, or Aubry–André (quasiperiodicity). Disorder samples stay attached to their sites while you keep editing.

**Assembling a composite lattice**

Add as many sublattices as you like, each with its own internal design, then drag them around the editing plane or type in positions and rotations. Couplings *between* sublattices follow their own distance law, decay, and cutoff, while each sublattice's internal couplings stay exactly as you designed them.

The output `H` is ordered sublattice by sublattice, and `B{k}` lists the sites of sublattice `k`, so `H(B{k},B{k})` is its block. The simulations use `B` to compute statistics in each sublattice's own modes as well as for the full lattice.

**Saving, loading, and viewing modes**

**Save** writes the whole editable design to a `.mat` file (by default into the example-lattice folder), and **Load** brings it back for more editing. **Build** returns `H` and `B`. In your own scripts you can load a saved lattice without opening the editor at all:

```matlab
lattices = fullfile(codes_root(), 'MATLAB', 'Data', ...
    'System configurations', 'Lattice');
[H, B] = lattice_config(true, fullfile(lattices, 'Jx_4x4'));
```

With the first argument set to `true`, a mode viewer opens afterward, showing the spectrum and every mode's intensity and phase drawn on the lattice itself, for the full lattice and for each sublattice.

**Example lattices** (in `MATLAB/Data/System configurations/Lattice`):

| File | Sites | Description |
| --- | --- | --- |
| `4_line`, `5_line` | 4, 5 | Short chains |
| `14_ring` | 14 | Ring |
| `Jx_3x2` to `Jx_6x6` | 6 to 36 | Two-dimensional J<sub>x</sub> lattices |
| `double_test` | 9 + 3 | Composite lattice with two sublattices |
| `triple_test` | 9 + 7 + 8 | Composite lattice with three sublattices |

## Simulating lattices: the DNLSE

The lattice simulations solve the discrete nonlinear Schrödinger equation

```math
i\,\frac{da_n}{dz} = \sum_m H_{nm}\, a_m + |a_n|^2 a_n ,
```

where $a_n$ is the field in waveguide $n$ and $H$ comes from the lattice builder. For a Hermitian $H$, two quantities are conserved: the total power $P = \sum_n |a_n|^2$ and the Hamiltonian $\sum_{nm} a_n^{\ast} H_{nm} a_m + \tfrac{1}{2}\sum_n |a_n|^4$.

`MATLAB/Operators/Propagation/DNLSE/kerr_dnlse.m` runs the whole sequence:

1. **Load a lattice** (`Jx_4x4` by default) and open its mode viewer.
2. **Launch an ensemble.** Spread some power across a few chosen modes, then add amplitude and phase noise and randomize the phases, so every member of the ensemble is a different realization.
3. **Propagate** each member with `ode45` at tight tolerances.
4. **Project onto the modes** to get the occupations $J_m = |c_m|^2$, for the full lattice and for each sublattice.
5. **Check conservation laws.** A viewer shows the power and the linear, nonlinear, and total energy. It also splits the nonlinear energy into a uniform-phase part and a four-wave-mixing part.
6. **Collect statistics** over the late portion of propagation and across all members, and compare them with theory.

Two more viewers open along the way. The **modal dynamics** viewer shows mode evolution, entropy evolution, three-mode trajectories, complex-plane portraits of each mode, and mutual coherence.

In the **thermodynamics** viewer, use the **MC**, **CC**, and **GC** checkboxes to overlay any combination of predictions on the simulated mean occupations, reciprocal occupations, marginal distributions, and Pearson correlations. Clear all three to see just the simulation. The two-mode joint view shows simulation data only.

### The theory side

When the nonlinearity is weak compared to the coupling, we can describe a state by its modal occupations $J_m$ and the eigenvalues $\varepsilon_m$ of $H$. All three ensembles use the same inputs: power $P$ and linear energy $U$. The difference is which quantities can fluctuate from one realization to the next.

| Ensemble | Power $\sum_m J_m$ | Linear energy $\sum_m \varepsilon_m J_m$ |
| --- | --- | --- |
| Microcanonical (MC) | Fixed at $P$ | Fixed at $U$ |
| Canonical (CC) | Fixed at $P$ | Mean $U$ |
| Grand canonical (GC) | Mean $P$ | Mean $U$ |

**Grand canonical (Rayleigh–Jeans).** The occupations are independent exponential random variables with means

```math
\langle J_m \rangle = \frac{T}{\varepsilon_m - \mu},
```

with the temperature $T$ and chemical potential $\mu$ fixed by the two mean constraints. A single mode can carry more than $P$. The viewer shows the common range $0 \leq J_m/P \leq 1$, but `gc_marginals` also evaluates the tail beyond that range.

**Canonical.** Here the modes share exactly $P$ units of power. On that fixed-power simplex, the probability density is proportional to $\exp(-\sum_m \varepsilon_m J_m/T)$. The solver finds the temperature that gives mean energy $U$. Unlike the grand canonical case, an increase in one occupation must be offset by decreases in others.

**Exact microcanonical.** For a finite number of modes $M$, I count every arrangement of occupations that has *exactly* power $P$ and energy $U$. The available phase-space volume is

```math
\Omega(U,P) = \int_{J_m \ge 0} \delta\Big(P - \sum_m J_m\Big)\, \delta\Big(U - \sum_m \varepsilon_m J_m\Big)\, d^M J ,
```

which the code evaluates in closed form, including degenerate spectra. The expressions can get computationally complex rather rapidly as the system scales in size, so the numerical implementations are designed carefully enough to avoid catastrophic cancellations. Everything else follows from it: the temperature $T = (\partial \ln\Omega / \partial U)^{-1}$, the chemical potential, the mean occupations, the full marginal distributions, and the correlations between modes. With only a handful of modes the average modal content differs noticeably from Rayleigh–Jeans, and the two generally agree as $M$ grows.

### Comparing the ensembles in MATLAB

After `init_pkg`, you can compare all three predictions without running a propagation:

```matlab
epsilon = [-2 -1 0 1 2];
P = 2;
U = -1;

[T_MC, mu_MC, S_MC, J_MC] = mc_intensives(U, P, epsilon);
[T_CC, mu_CC, S_CC, J_CC] = cc_intensives(U, P, epsilon);
[T_GC, mu_GC, S_GC, J_GC] = gc_intensives(U, P, epsilon);

disp([epsilon(:), J_MC, J_CC, J_GC])  % one row per mode
```

All three functions return `[T, mu, S, J]`: temperature, chemical potential, entropy (the natural log of the ordinary volume), and mean occupations. For a fixed spectrum, `U` and `P` can be equal-sized arrays, or either can be a scalar. Each column of `J` is one state, with modes in the original order. Omit the fourth output to skip the microcanonical first-moment calculations.

The same prefixes (`mc_`, `cc_`, `gc_`) work for the other statistics. For example, with the state above:

```matlab
alpha = [1 1 0 0 0];
J12 = cc_moments(U, P, epsilon, alpha);   % mean of J_1 * J_2
[x, pdf] = cc_marginals(1, linspace(0, P, 201), U, P, epsilon);
rho = cc_correlations(U, P, epsilon);     % Pearson correlation matrix
[W, signW, logW] = cc_weighted_volume(U, P, epsilon, alpha, [0 0]);
```

`alpha` contains one nonnegative integer exponent per mode. For the weighted volume, omit it or pass `[]` for the ordinary volume. The derivative orders `dO = [n_U, n_P]` default to `[0 0]`. The outputs are the value, its sign, and the logarithm of its absolute value. The canonical derivatives hold $1/T$ fixed; the grand canonical derivatives hold both $1/T$ and $-\mu/T$ fixed.

The microcanonical solver repeats
each energy `1 + alpha(k)` times and sums nonnegative contributions in a
triangular table. For derivatives, an unresolved subtraction is recomputed
only at the affected states using exact arithmetic.

`mc_intensives` and `mc_moments` take ratios in the log domain. At spectral
edges the solver uses inward limits, including signed zero temperature when
the volume vanishes. At an interior knot the derivative uses the left limit
at or below the mean energy per mode, and the right limit above it. A
constant spectrum has no ordinary energy density.

## Seeing the constraints

Fixing $P$ and $U$ confines the occupations to a convex polytope: all nonnegative occupations that add up to $P$, sliced by the energy plane $\sum_m \varepsilon_m J_m = U$. Two scripts in `MATLAB/Operators/Misc plots` let you look at it directly.

- `constrained_dynamics.m` runs the DNLSE pipeline on `Jx_3x3`, then animates the trajectories of $(J_1, J_2, J_3)$ moving through the allowed region, side by side with the relative phases. You can play, pause, scrub, rotate, and switch to the ensemble average.
- `manifold_visualization.m` is an interactive explorer of that polytope. Choose which three occupations to plot and use sliders for the rest. The launch point and the microcanonical equilibrium are marked.

## Beam propagation (BPM)

Both scripts in `MATLAB/Operators/Propagation/BPM` use the split-step Fourier method.

- **`bpm_xz.m`: beams in space.** A paraxial beam in a 2D refractive-index landscape $n(x,z)$ with Kerr nonlinearity. A built-in finite-difference mode solver finds the guided modes, so you can launch them directly. The default is a single waveguide with its first two modes launched. Commented out and ready to go: a single soliton, two interacting solitons with a relative phase, a waveguide with a Gaussian launch, a directional coupler, and manual Gaussian or sech launches. The index is stored at every $z$ step, so structures that change along $z$ just mean filling in that array.
- **`bpm_tz.m`: light in time.** The classic fiber NLSE, with dispersion from a fused-silica Sellmeier model, loss, and self-phase modulation. It handles pulses like any temporal split-step code. The configuration I pushed, though, is a finite-linewidth CW laser: an ensemble of fields with random-walk phase noise, whose averaged spectra show how the line broadens. For classic pulse propagation, replace the initial field with your pulse and use a single ensemble member.

## Coming soon

These are on their way. No dates, but they're coming.

- **Multimode NLSE (MMNLSE).** A coupled-mode solver for multimode fibers and waveguides. It propagates the complex amplitudes of the guided modes, coupled to each other through four-wave mixing and random linear mode coupling. The propagation engine is basically done, and it's blazing fast. The tools for setting up the excitation are what I'm still building. Mode solving with COMSOL, including the COMSOL models, will arrive with it. It plugs straight into the same statistics and thermodynamics viewers described above.
- **Lugiato–Lefever equation (LLE).** Codes for driven, lossy Kerr resonators. Turns out they thermalize too!

## License

MIT. See [`LICENSE`](LICENSE).
