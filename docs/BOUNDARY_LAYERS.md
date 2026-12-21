# Boundary-layer sizing

Vortek chooses prism-layer parameters automatically in two stages: a lean initial mesh to obtain a first wall-shear field quickly, followed by a physics-driven refined layer stack sized from that wall shear.

The implementation lives in:
- `crates/vortek-engine/src/mesh.rs` (`initial_layer_plan`, `layer_regime`, `refined_layer_plan`)
- `crates/vortek-engine/src/snappy.rs` (`snappy_refined_layer_plan`)
- `hexcoremesher/src/layers.rs` (`grow_on_first_height`)

---

## 1. Valid $y^+$ regimes

Turbulent RANS boundary layers are only physically valid in two regimes; the **buffer layer ($1 < y^+ < 30$)** must be avoided for validation and production runs:

| Regime (`wall_treatment`) | Target $y^+$ | Valid band | Growth band $r$ (nominal) | Layer guardrails $N$ |
|---|---|---|---|---|
| `wall-functions` (default) | auto upper band (`50–200`, initial `100`) | `30 – 300` | `1.15 – 1.25` (`1.20`) | `3 – 14` |
| `wall-resolved` | `1` | `<= 1` | `1.15 – 1.20` (`1.15`) | `5 – 40` (`5 – 30` in snappy) |

For wall functions, Vortek does **not** pin a low fixed target like $y^+ = 50$ when refining automatically: `auto_wall_function_yplus` targets the **upper end of the valid `[30, 300]` band** (`min(260 / (u_tau_95 / u_tau_50), 0.12 * delta^+)` clamped to `[50, 200]`), keeping high-shear faces safely below `300` and inside the log-law fraction of $\delta_{99}$ while using as few layers and wall cells as possible.

Requesting a manual `--yplus` in `(1.5, 30.0)` logs a buffer-layer warning.

---

## 2. Initial mesh (`initial_layer_plan`)

The first mesh always uses **3 lean layers at growth `1.2`** (unless overridden in `[mesh]`):
- For turbulent flows (`Re > 2000`), an analytical Schlichting skin-friction estimate gives a first-layer height targeting $y^+ \approx 50$.
- The stack height is capped at `5%` of streamwise length (external flow) or `10%` of the smallest channel extent per wall (internal flow), and the top layer is capped at `0.5 × max_cell_size`.
- This keeps the first solve fast while producing a clean wall-shear distribution `wallShearStress` for the refinement pass.

---

## 3. Refined mesh (`refined_layer_plan` — `hexcore`)

On `vortek refine`, the solver exports `wallShearStress` ($\tau_w/\rho$) on all wall faces, giving local friction velocity $u_\tau = \sqrt{|\tau_w/\rho|}$ and target local first-layer height:

$$h_1(p) = \frac{2 \, y^+ \, \nu}{u_\tau(p)}$$

### Base height vs. local thinning
`hexcoremesher::layers::grow_on_first_height` builds a smooth outer stack surface of uniform nominal height:

$$H_{\text{stack}} = h_{1,\text{base}} \cdot \frac{r^N - 1}{r - 1}$$

and thins $h_1(p)$ locally downward wherever shear is higher than the base value by solving for a per-vertex local growth ratio $r_{\text{local}}(p) \in [1.0, 1.45]$.

- $h_{1,\text{base}}$ is computed from $u_{\tau,\text{base}} = \max(u_{\tau,20\%},\; u_{\tau,50\%}/3)$, so 80% of wall faces hit their exact local $y^+$ while stagnation points do not blow up the stack.
- **Critical invariant:** $(N, r)$ must be solved against **$h_{1,\text{base}}$**, not $h_{1,\text{med}}$. Solving against $h_{1,\text{med}}$ and passing $h_{1,\text{base}}$ to the mesher overshoots $\delta_{99}$ by ~2×.

### Target shear-layer thickness ($\delta_{99}$)
The layer stack is sized to cover the full turbulent boundary-layer thickness:

$$\delta_{99} = 0.37 \, L \, Re_L^{-0.2}, \qquad \delta_{\text{target}} = \min(\delta_{99},\; \delta_{\text{cap}})$$

where $\delta_{\text{cap}}$ prevents opposite walls from colliding:
- External flow (`[domain] around`): `0.10 × stream_length`
- Internal flow: `0.10 × min_extent` (wall functions) or `0.12 × min_extent` (wall-resolved) per wall

### Joint `(N, r)` selection
For each candidate $N \in [N_{\min}, N_{\max}]$, Vortek solves for $r \in [r_{\min}, r_{\max}]$ (rounded to 3 decimals) such that $h_{1,\text{base}} \cdot \text{stack\_factor}(N, r) = \delta_{\text{target}}$, then selects the $(N, r)$ minimizing a combined score of:

1. **$\delta_{99}$ match:** $|\ln(H_{\text{stack}} / \delta_{\text{target}})|$, plus penalties if $H_{\text{stack}} > \delta_{\text{cap}}$ or $h_{\text{top}} > 0.5 \, h_{\max}$.
2. **Median-shear coverage:** checks that median-shear faces ($h_{1,\text{med}}$) can still reach $\delta_{\text{target}}$ within `hexcoremesher`'s `1.45` local growth cap.
3. **Smooth growth preference:** gentle tie-break towards the regime's nominal growth (`1.20` WF, `1.15` WR) when multiple $(N, r)$ pairs hit $\delta_{\text{target}}$ equally well.
4. **Core cell transition:** light tie-break aligning the outermost prism layer $h_{\text{top}} = h_{1,\text{base}} r^{N-1}$ to `0.5 × wall_cell` of the nearest octree level.

Explicit user overrides in `[mesh]` (`first_layer_height`, `layers`, `layer_growth`) are always respected; any unset parameter is tuned to fit the specified ones.

### Why the layer guardrails span `3–14` (WF) and `5–40` (WR)
The guardrails are **safety bounds**, not a free tuning window. The required layer count is set by the physics ratio:

$$\frac{\delta_{99}}{h_1} = \frac{\delta_{99} \, u_\tau}{2 \, y^+ \, \nu} \approx \frac{0.032}{y^+} \, Re_L^{0.7}$$

Across practical geometries and Reynolds numbers, that ratio spans two orders of magnitude:

| Case & regime | Typical $\delta_{99} / h_{1,\text{base}}$ | Chosen $N$ | Chosen $r$ | $h_{1,\text{base}}$ | Stack vs. $\delta_{99}$ |
|---|---|---|---|---|---|
| Narrow 50 mm duct, WF (`y+ = 50`, capped) | `~2.7` | `3` | `1.150` | `1.44 mm` | `5.0 mm` (`1.00× cap`) |
| `motorBike` (2 m, 20 m/s), WF (`y+ = 50`) | `~12.3` | `7` | `1.184` | `3.13 mm` | `38.4 mm` (`1.00×`) |
| `DrivAer` (4.6 m, 38.9 m/s), WF (`y+ = 50`) | `~37.1` | `12` | `1.190` | `1.77 mm` | `65.6 mm` (`1.00×`) |
| High-$Re$ car/truck, WF (`y+ = 30`) | `~80` | `14` | `1.250` | — | covers $\delta_{99}$ |
| Narrow 50 mm duct, WR (`y+ = 1`) | `~160` | `23` | `1.151` | `0.038 mm` | `6.0 mm` (`1.00× cap`) |
| `motorBike` (2 m, 20 m/s), WR (`y+ = 1`) | `~614` | `32` | `1.153` | `0.062 mm` | `38.5 mm` (`1.00×`) |
| `DrivAer` (4.6 m, 38.9 m/s), WR (`y+ = 1`) | `~1855` | `40` | `1.151` | `0.035 mm` | `64.6 mm` (`0.99×`) |

- Low lower bounds (`3` WF, `5` WR) stop narrow internal ducts or low-$Re$ cases from forcing excessive layers that would collide across the channel.
- Upper bounds (`14` WF, `40` WR) cover full-scale automotive external aerodynamics through $\delta_{99}$ while preventing runaway extrusion counts at extreme $Re$.

---

## 4. Refined mesh (`snappy_refined_layer_plan` — `snappyHexMesh`)

With `snappyHexMesh` (`relativeSizes true; finalLayerThickness 0.5;`), the outermost layer is fixed to $h_{\text{final}} = 0.5 \, h_{\text{wall,base}}$ and the first layer follows as $h_1 = h_{\text{final}} / r^{N-1}$.

`snappy_refined_layer_plan` uses the same regime growth bands (`1.15–1.25` WF, `1.15–1.20` WR) and layer bounds (`3–14` WF, `5–30` WR) to pick $(N, r)$ so $h_1$ matches the 40th-percentile wall-shear target at the base wall cell size, while `refineHexMesh` locally halves/quarters high-shear wall zones so $h_1$ shrinks in lockstep. For wall-resolved cases needing $> 18$ layers, the base wall level is automatically bumped by one octree level and $(N, r)$ re-solved so layers remain compact.

---

## 5. TODO / Future work: Local $\delta_{99}(x)$ and locally varying stack height

### Current limitation
- `refined_layer_plan` computes a single global $\delta_{99} = 0.37\,L\,Re_L^{-0.2}$ from the body's streamwise length.
- `hexcoremesher::layers::grow_on_first_height` adapts $h_1(p)$ locally from `wallShearStress`, but solves for a per-vertex local growth ratio (up to `1.45`) so the outer stack still reaches the same global height everywhere (keeping the prism-to-hexcore transition smooth).
- As a result, the full layer stack has roughly uniform total thickness from nose to tail (over-thick near stagnation, right-sized toward the rear).

### Planned experiment
- Estimate boundary-layer thickness $\delta_{99}(p)$ **locally** from the coarse initial solution (e.g., marching along wall normals using a total-pressure loss $\Delta C_{p0}$, vorticity, or $U/U_e = 0.99$ criterion, smoothed and clamped cleanly in separated wakes).
- Feed a spatially varying target stack height $H_{\text{stack}}(p)$ (and matching local hex-core keep-out / transition sizing) into `hexcoremesher` so the entire layer stack grows thin near stagnation and thickens downstream with the physical shear layer.
- Validate whether local $\delta_{99}(p)$ reduces cell count and improves prism/core transition quality without hurting drag/lift accuracy or robustness.
