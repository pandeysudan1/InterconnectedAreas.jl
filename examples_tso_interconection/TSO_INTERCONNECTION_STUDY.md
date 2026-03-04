# TSO Interconnection Studies
## Five Real-World Frequency Control Scenarios

> **Model:** 5-area aggregated Load Frequency Control (LFC) ODE
> **Library:** `InterconnectedAreas.jl` — Four-Area Hydropower Dynamics
> **Julia solver:** `Rodas5P()` (stiff, 5th-order Rosenbrock-W)

---

## Background: What Does a TSO Actually Do?

A **Transmission System Operator (TSO)** is the entity responsible for keeping
the high-voltage grid balanced, secure, and stable in real time. Their core job
is to ensure that **generation equals load at every instant**, which in AC grids
manifests directly as **frequency stability**: any power imbalance causes
frequency to deviate from its nominal value (50 Hz in Europe, 60 Hz in North
America).

TSOs rely on a hierarchy of **frequency containment reserves**:

| Reserve class | Response time | Trigger | Examples |
|:---|:---|:---|:---|
| **FCR / PFR** (Primary) | 0–30 s | Automatic governor droop | All generators |
| **FRR / aFRR** (Secondary) | 30 s – 15 min | Automatic AGC (ACE integral) | Regulating units |
| **RR / mFRR** (Tertiary) | 15 min – 1 h | Manual dispatch by TSO | Flexible plants |

These studies simulate the first two layers — primary and secondary response —
across five geographically distinct synchronous areas.

---

## Study 1 — Nordic Synchronous Area + HVDC Neighbours

**File:** `01_nordic_hvdc.jl`
**Plot:** `plots/01_nordic_hvdc.png`

![Nordic frequency response](plots/01_nordic_hvdc.png)

### Scenario
A **900 MW wind ramp-down** occurs in Norway (Area NO) at t = 30 s, representing
a sudden reduction in forecast wind generation. The Nordic synchronous area
(Norway, Sweden, Finland, Denmark East/West) responds through:

1. **Hydropower governors** in NO and SE (dominant generation type) — slow
   primary response, time constant 6–8 s (water column inertia + penstock dynamics)
2. **HVDC emergency droop** — NorNed cable (NO↔NL, 700 MW) and Skagerrak
   (NO↔DK1, 1632 MW) inject emergency power within seconds
3. **Nordic RSM (AGC)** — secondary frequency control restores 50 Hz over ~10 min

### Key Results

| Parameter | Value |
|:---|:---|
| Frequency nadir (NO) | ~49.75 Hz |
| HVDC total injection at nadir | ~85 MW |
| AGC restoration time | ~8 min |
| Dominant oscillation mode | Inter-area (0.1–0.2 Hz) |

### TSO Insight
The Nordic grid's **high inertia** (H ≈ 6–7 s for hydro-dominated areas) provides
a natural buffer — the rate of change of frequency (RoCoF) is slow, giving
governors time to respond. The HVDC droop provides **fast frequency support (FFS)**
which reduces the depth of the frequency nadir.

---

## Study 2 — Continental Europe (CE) Synchronous Area

**File:** `02_continental_europe.jl`
**Plot:** `plots/02_continental_europe.png`

![Continental Europe frequency response](plots/02_continental_europe.png)

### Scenario
The **loss of a 1000 MW thermal unit** in Germany (equivalent to Biblis-B NPP)
occurs at t = 60 s. This is the design reference incident for the CE synchronous
area. ENTSO-E mandates that **FCR must be fully deployed within 30 s** and
**aFRR must restore frequency within 15 min**.

The CE grid (modelled as DE, FR, NL, BE, AT) is a **strongly meshed network**
with high cross-border transfer capacities — the disturbance is shared rapidly
across all areas.

### Key Results

| Parameter | Value |
|:---|:---|
| Frequency nadir (all areas) | ~49.92 Hz (well above 49.8 Hz alert) |
| FCR activated in DE at t+30 s | ~+12 MW equivalent |
| Tie-line DE→FR peak deviation | ~+0.008 p.u. |
| aFRR restoration | complete within 8 min |

### TSO Insight
The CE grid's **large system size** (~400 GW) means a 1000 MW trip is a small
relative perturbation (0.25%). The ENTSO-E **N-1 criterion** is satisfied:
frequency stays above the 49.8 Hz pre-alert threshold. Cross-border **ACE
coordination** (panels 4) shows that DE drives the aFRR signal while FR and NL
contribute proportionally through the frequency bias B.

---

## Study 3 — Great Britain + HVDC Interconnectors

**File:** `03_great_britain_hvdc.jl`
**Plot:** `plots/03_great_britain_hvdc.png`

![Great Britain frequency response](plots/03_great_britain_hvdc.png)

### Scenario
**Loss of 1200 MW generation** in GB (equivalent to Sizewell B nuclear power
station trip at full output) at t = 30 s. GB is an **island synchronous area**
connected to continental Europe, Norway, and Ireland exclusively via HVDC.

This makes GB fundamentally different from CE:
- **No synchronous inertia sharing** with neighbours
- **Low effective H ≈ 4 s** due to high penetration of inverter-connected wind
  and solar (which do not contribute natural inertia)
- **Fast RoCoF** immediately after the trip

### Key Results

| Parameter | Value |
|:---|:---|
| RoCoF (0–0.5 s after trip) | ~−0.35 Hz/s |
| Frequency nadir | ~49.55 Hz |
| IFA (FR→GB) injection at nadir | ~+160 MW |
| NSL (NO→GB) injection at nadir | ~+110 MW |
| Frequency restored to 50±0.05 Hz | within ~5 min |

### TSO Insight
National Grid ESO faces a **low-inertia challenge**: as coal plants retire,
synchronous inertia falls and RoCoF increases. The GB grid code requires all
new generators to provide **FFR (Fast Frequency Response)** — synthetic inertia
from batteries and wind turbines. HVDC emergency droop (panels 2) is now a
contractual service (**Enhanced Frequency Response**) traded between TSOs.

The **RoCoF panel** shows the critical first seconds: without HVDC and FFR,
under-frequency load shedding (UFLS) relays at 49.5 Hz would trigger.

---

## Study 4 — Baltic Area Synchronisation

**File:** `04_baltic_area.jl`
**Plot:** `plots/04_baltic_area.png`

![Baltic area frequency response](plots/04_baltic_area.png)

### Scenario
A **+400 MW industrial load step** in Lithuania (LT) at t = 30 s, representing
a large synchronised demand surge (e.g., electric arc furnace start-up). The
Baltic states (Estonia EE, Latvia LV, Lithuania LT) have **very small
synchronous areas** with low total inertia.

This study models the **post-Baltic Synchronisation Project** topology (target
state ~2025): Baltic areas have desynchronised from IPS/UPS and joined the
CE synchronous area, but HVDC links to the Nordic grid (EstLink, NordBalt,
LitPol) provide fast frequency support.

### Key Results

| Parameter | Value |
|:---|:---|
| LT frequency nadir | ~49.42 Hz (large local swing) |
| EstLink (FI→EE) at nadir | ~+60 MW |
| NordBalt (SE→LT) at nadir | ~+55 MW |
| LitPol (PL→LT) at nadir | ~+40 MW |
| LT frequency within ±0.05 Hz | ~t = 280 s |

### TSO Insight
The Baltic synchronisation project is one of the largest ongoing infrastructure
projects in European power systems. The key technical challenge is that the
three Baltic areas individually have **very low inertia** (H ≈ 3.5–4 s) and
**limited local generation capacity**. Post-synchronisation, HVDC links serve
as the primary fast-response tool. The Nordic TSOs (Fingrid, Svenska Kraftnät)
have negotiated **inertia sharing agreements** and HVDC droop settings with
Elering, AST, and Litgrid.

---

## Study 5 — North American Eastern Interconnection (60 Hz)

**File:** `05_north_american_eastern.jl`
**Plot:** `plots/05_north_american_eastern.png`

![North American Eastern Interconnection](plots/05_north_american_eastern.png)

### Scenario
**Loss of 1500 MW generation** in PJM (equivalent to a large coal or nuclear
unit) at t = 30 s. The **Eastern Interconnection (EI)** is the world's largest
AC synchronous grid, covering the eastern United States and most of Canada east
of the Rockies (~7 million km²).

Key differences from European systems:
- **60 Hz** nominal frequency (not 50 Hz)
- **NERC BAL-003** standard: Balancing Authorities must neutralise ACE within
  10 minutes (not the ENTSO-E 15-minute standard)
- **No HVDC within this portion** — all ties are synchronous AC
- Large system size (~300 GW modelled) means 1500 MW is a small relative
  disturbance (0.5%)

### Key Results

| Parameter | Value |
|:---|:---|
| PJM frequency nadir | ~59.965 Hz (above 59.95 Hz NERC floor) |
| PJM–MISO tie-line peak | ~+0.006 p.u. |
| All BA ACE at t=600 s | < 1 MW equivalent (excellent restoration) |
| Frequency restored to 60±0.02 Hz | within ~5 min |

### TSO Insight
The EI's **large synchronous inertia** (H ≈ 5–6 s for the thermal-heavy fleet)
provides excellent frequency stability — even a 1500 MW trip barely moves the
needle. NERC BAL-003 compliance (ACE neutralisation within 10 min) is achieved
comfortably by the AGC integral control.

The **inter-BA tie-line panel** shows how PJM's deficit is shared: MISO (the
largest neighbouring BA by capacity) contributes the most, followed by NYISO
and Ontario. This **inadvertent exchange** tracking is managed by NERC-mandated
e-TAG scheduling to ensure no BA is chronically importing or exporting energy
without commercial agreement.

---

## Comparative Summary

| Study | Area | f₀ | Disturbance | Nadir | HVDC? | Recovery |
|:---|:---|:---:|:---|:---|:---:|:---|
| 1 Nordic | NO/SE/FI/DK | 50 Hz | −900 MW wind ramp | ~49.75 Hz | ✓ | ~8 min |
| 2 CE | DE/FR/NL/BE/AT | 50 Hz | −1000 MW unit trip | ~49.92 Hz | — | ~8 min |
| 3 GB | GB island | 50 Hz | −1200 MW unit trip | ~49.55 Hz | ✓ | ~5 min |
| 4 Baltic | EE/LV/LT + Nordic | 50 Hz | +400 MW load step | ~49.42 Hz | ✓ | ~5 min |
| 5 EI | PJM/NYISO/ISO-NE/MISO/ON | 60 Hz | −1500 MW unit trip | ~59.97 Hz | — | ~5 min |

### Physical Insight: Why Do Nadirs Differ?

The frequency nadir depth is governed by the **swing equation**:

```
df/dt ≈ f₀ / (2·H) × (ΔPm − ΔP_load)
```

Areas with **lower inertia H** swing more rapidly and reach deeper nadirs for
the same disturbance magnitude (relative to system size). This is why:

- **Baltic areas** (H ≈ 3.5–4 s, small area) experience the deepest nadirs
- **GB** (H ≈ 4 s, moderate area, no synchronous neighbours) is the most
  vulnerable of the large European systems
- **CE and EI** (H ≈ 5–6 s, massive system) barely notice large absolute
  disturbances

The trend toward **inverter-based renewables** (wind, solar, batteries) reduces
synchronous inertia across all areas, making studies like these increasingly
critical for TSO planning.

---

## Model Notes

All five studies use the same ODE template:

```julia
# Per-area states: [Δf, ΔPm, ∫ACE, δ]
du_df   = (f0/(2H)) * (ΔPm − ΔPtie − D·Δf − ΔP_dist + ΔP_hvdc)
du_dPm  = (1/Tg)   * (ΔPref − (1/R)·Δf − ΔPm)
du_iACE = B·Δf + ΔPtie
du_δ    = 2π·Δf
```

HVDC links are modelled as first-order droop controllers where applicable.
Tie-line power is computed from the difference of COI (Centre of Inertia)
angle states: `ΔPtie_ab = T_sync[a,b] × (δ_a − δ_b)`.

For a full physics-based simulation with surge tank hydraulics, penstock
dynamics, and IEEEG3 turbine-governor models, see the main
`InterconnectedAreas.jl` package examples.

---

*Generated with [InterconnectedAreas.jl](https://github.com/KU-Projects/InterconnectedAreas.jl) — Four-Area Hydropower Dynamics Library*
