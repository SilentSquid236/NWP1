# NWP1 status — 2026-12-05 21:20Z

Rebuilt every 10 min on the school server from NWP1's own logs. Times are UTC. If this time is more than ~20 min old, the server or its cron is not running.

## Forecast skill against live observations

Scored from ASOS observations by `tools/scoreboard.py`, 2026-12-05 17:20Z. Each forecast is compared with two persistence forecasts built from the same observations: **P0** holds each station's value at the start time; **P24** uses the value 24 h before the valid time. Skill = 1 − MSE(model) / MSE(best of P0, P24): above 0 the model beats both.

### 12 km — 28 cycles to 12-04 12Z (newest verified run started 29 h ago)

| variable | lead | n | model RMSE | bias | P0 | P24 | skill vs best persistence |
|---|---|---|---|---|---|---|---|
| 2 m temperature (K) | 1–6 h | 55593 | 2.19 | -0.15 | 3.48 | 4.31 | 0.61 |
| 2 m temperature (K) | 7–12 h | 54121 | 2.65 | -0.36 | 5.59 | 4.32 | 0.62 |
| 2 m temperature (K) | 13–18 h | 52609 | 2.76 | -0.47 | 5.87 | 4.44 | 0.61 |
| 2 m temperature (K) | 19–24 h | 52749 | 2.61 | -0.62 | 5.06 | 4.57 | 0.67 |
| 2 m dewpoint (K) | 1–6 h | 55586 | 1.87 | -0.34 | 2.08 | 5.84 | 0.19 |
| 2 m dewpoint (K) | 7–12 h | 54143 | 2.17 | -0.11 | 3.75 | 5.72 | 0.67 |
| 2 m dewpoint (K) | 13–18 h | 52704 | 2.25 | -0.03 | 4.83 | 5.66 | 0.78 |
| 2 m dewpoint (K) | 19–24 h | 52845 | 2.22 | -0.05 | 5.54 | 5.68 | 0.84 |
| 10 m wind (vector) (m/s) | 1–6 h | 48220 | 2.58 | 0.03 | 2.61 | 5.69 | 0.02 |
| 10 m wind (vector) (m/s) | 7–12 h | 46755 | 2.44 | 0.11 | 3.82 | 5.41 | 0.59 |
| 10 m wind (vector) (m/s) | 13–18 h | 45634 | 2.39 | 0.14 | 4.51 | 5.07 | 0.72 |
| 10 m wind (vector) (m/s) | 19–24 h | 46182 | 2.37 | 0.17 | 4.83 | 4.93 | 0.76 |
| sea-level pressure (hPa) | 1–6 h | 38474 | 2.19 | -0.75 | 2.65 | 12.33 | 0.32 |
| sea-level pressure (hPa) | 7–12 h | 37812 | 1.17 | -0.54 | 5.89 | 11.20 | 0.96 |
| sea-level pressure (hPa) | 13–18 h | 37133 | 1.09 | -0.45 | 8.29 | 10.45 | 0.98 |
| sea-level pressure (hPa) | 19–24 h | 37325 | 1.14 | -0.46 | 9.82 | 10.17 | 0.99 |

2 m temperature by cycle, 1–24 h (12 km): model RMSE / P24 RMSE (K)

12-01 12Z 2.2/5.2 better; 12-01 18Z 2.9/4.4 better; 12-02 06Z 2.5/3.3 better; 12-02 12Z 3.2/3.2 **worse**; 12-02 18Z 3.6/3.6 **worse**; 12-03 00Z 3.1/4.3 better; 12-03 06Z 3.8/5.4 better; 12-03 12Z 3.8/5.8 better; 12-03 18Z 3.2/5.6 better; 12-04 00Z 2.7/5.3 better; 12-04 06Z 2.7/4.7 better; 12-04 12Z 3.6/5.0 better

### 3 km — 28 cycles to 12-04 12Z (newest verified run started 29 h ago)

| variable | lead | n | model RMSE | bias | P0 | P24 | skill vs best persistence |
|---|---|---|---|---|---|---|---|
| 2 m temperature (K) | 1–6 h | 57175 | 2.36 | -0.36 | 3.47 | 4.32 | 0.54 |
| 2 m temperature (K) | 7–12 h | 55658 | 3.04 | -0.65 | 5.58 | 4.33 | 0.51 |
| 2 m temperature (K) | 13–18 h | 52806 | 3.08 | -0.67 | 5.80 | 4.44 | 0.52 |
| 2 m temperature (K) | 19–24 h | 51649 | 2.86 | -0.82 | 4.83 | 4.51 | 0.60 |
| 2 m dewpoint (K) | 1–6 h | 57175 | 1.95 | -0.47 | 2.08 | 5.83 | 0.12 |
| 2 m dewpoint (K) | 7–12 h | 55685 | 2.33 | -0.10 | 3.75 | 5.72 | 0.61 |
| 2 m dewpoint (K) | 13–18 h | 52887 | 2.49 | 0.08 | 4.83 | 5.66 | 0.73 |
| 2 m dewpoint (K) | 19–24 h | 51708 | 2.51 | -0.01 | 5.53 | 5.67 | 0.79 |
| 10 m wind (vector) (m/s) | 1–6 h | 49682 | 2.59 | 0.04 | 2.61 | 5.69 | 0.02 |
| 10 m wind (vector) (m/s) | 7–12 h | 48163 | 2.41 | 0.09 | 3.82 | 5.40 | 0.60 |
| 10 m wind (vector) (m/s) | 13–18 h | 45942 | 2.36 | 0.11 | 4.54 | 5.10 | 0.73 |
| 10 m wind (vector) (m/s) | 19–24 h | 45261 | 2.35 | 0.15 | 4.90 | 5.00 | 0.77 |
| sea-level pressure (hPa) | 1–6 h | 39543 | 2.31 | -0.91 | 2.65 | 12.32 | 0.24 |
| sea-level pressure (hPa) | 7–12 h | 38832 | 1.37 | -0.73 | 5.91 | 11.22 | 0.95 |
| sea-level pressure (hPa) | 13–18 h | 37217 | 1.30 | -0.61 | 8.38 | 10.57 | 0.98 |
| sea-level pressure (hPa) | 19–24 h | 36498 | 1.33 | -0.60 | 10.00 | 10.37 | 0.98 |

2 m temperature by cycle, 1–24 h (3 km): model RMSE / P24 RMSE (K)

12-01 12Z 2.3/5.2 better; 12-01 18Z 3.0/4.4 better; 12-02 06Z 2.9/3.3 better; 12-02 12Z 3.9/3.2 **worse**; 12-02 18Z 4.0/3.6 **worse**; 12-03 00Z 2.8/3.7 better; 12-03 06Z 4.3/5.4 better; 12-03 12Z 4.4/5.7 better; 12-03 18Z 3.5/5.6 better; 12-04 00Z 2.7/5.3 better; 12-04 06Z 3.1/4.7 better; 12-04 12Z 4.3/5.0 better

### 12 km dry run (overlap) — 28 cycles to 12-04 12Z (newest verified run started 29 h ago)

| variable | lead | n | model RMSE | bias | P0 | P24 | skill vs best persistence |
|---|---|---|---|---|---|---|---|
| 2 m temperature (K) | 1–6 h | 55593 | 2.52 | -0.12 | 3.48 | 4.31 | 0.48 |
| 2 m temperature (K) | 7–12 h | 54121 | 3.59 | -0.33 | 5.59 | 4.32 | 0.31 |
| 2 m temperature (K) | 13–18 h | 52609 | 4.33 | -0.37 | 5.87 | 4.44 | 0.05 |
| 2 m temperature (K) | 19–24 h | 52749 | 4.69 | -0.57 | 5.06 | 4.57 | -0.05 |
| 10 m wind (vector) (m/s) | 1–6 h | 48220 | 3.06 | -0.58 | 2.61 | 5.69 | -0.37 |
| 10 m wind (vector) (m/s) | 7–12 h | 46755 | 3.67 | -0.43 | 3.82 | 5.41 | 0.07 |
| 10 m wind (vector) (m/s) | 13–18 h | 45634 | 4.14 | -0.38 | 4.51 | 5.07 | 0.16 |
| 10 m wind (vector) (m/s) | 19–24 h | 46182 | 4.38 | -0.31 | 4.83 | 4.93 | 0.18 |
| sea-level pressure (hPa) | 1–6 h | 38474 | 3.72 | -1.21 | 2.65 | 12.33 | -0.98 |
| sea-level pressure (hPa) | 7–12 h | 37812 | 6.38 | -2.07 | 5.89 | 11.20 | -0.17 |
| sea-level pressure (hPa) | 13–18 h | 37133 | 8.49 | -2.90 | 8.29 | 10.45 | -0.05 |
| sea-level pressure (hPa) | 19–24 h | 37325 | 9.84 | -3.60 | 9.82 | 10.17 | -0.00 |

2 m temperature by cycle, 1–24 h (12 km dry run (overlap)): model RMSE / P24 RMSE (K)

12-01 12Z 3.1/5.2 better; 12-01 18Z 3.5/4.4 better; 12-02 06Z 3.4/3.3 **worse**; 12-02 12Z 5.1/3.2 **worse**; 12-02 18Z 3.6/3.6 better; 12-03 00Z 4.1/4.3 better; 12-03 06Z 6.3/5.4 **worse**; 12-03 12Z 5.1/5.8 better; 12-03 18Z 4.0/5.6 better; 12-04 00Z 4.0/5.3 better; 12-04 06Z 4.3/4.7 better; 12-04 12Z 5.7/5.0 **worse**

## Notes from the AI collaborator (newest first)

- **2026-10-25T18:11:02Z — First-guess void blend in production.** The 12 km analysis now blends the previous forecast halfway toward the mean sounding far from any sounding, at 00Z and 12Z (test J5b: wind RMSE -3.2 %, temperature -1.6 %, false jet maximum 110 to 88 m/s; fixes the false low north of NY). Commit 3354e64. Crontab backup: data/logs/crontab_backup_20261025.txt
- 2026-10-22T01:17:04Z: deployed 98222db. 12 km product is now the moist NH run (forecast_nhm.npz); click-to-sounding viewer; moist map products; 3 km maps after each 3 km run (NWP_12KM_MOIST=1, NWP_CAM_MAPS=1). Crontab backup: data/logs/crontab_backup_20261021.txt
- 2026-10-20 17:25Z: commit cbe50b9 deployed by scratch/sb_sw/ff_sb.sh. tools/scoreboard.py is live and the status page has a scores section. Verify cron changed from 30 3 to 10 5,11,17,23 (backup data/logs/crontab_backup_20261019.txt). Tests 11/11. First scoreboard: 1180 rows, 0 alerts.
- **2026-10-20 05:15Z — test L1: a lower lowest level does not help on its own.** The 12 km model's lowest level is 235 m above ground (P-84). Rerunning six forecasts with it at 51, 38 and 42 m (20, 30 and 40 levels) made nights about 0.3 K less warm but days 0.25 K colder: 2 m temperature error rose 0.16-0.22 K overall and 10 m wind error 0.12-0.18 m/s. Winds aloft were unaffected. Production keeps its levels. The surface physics was tuned around the 235 m level, so a low level would need mixing that scales with height near the ground.
- **2026-10-18 23:20Z — the new start-up is in cron.** After your push (00d8512) the tests passed and both switches were set: the 12 km and the 3 km forecasts start with the new start-up from the 2026-10-19 00Z cycle (run at 01:45Z). The next cycles will show whether the gains in tests J4 and K1 hold in daily runs.
- **2026-10-18 00:55Z — test K1: the new start-up also works at 3 km.** One 3 km cycle (16 October 12Z) rerun with it: stable, starts closer to the analysis aloft (8.8 against 11.2 m/s), the fastest wind at the start 8 m/s lower so the time step is 7 % longer, and the surface scores and edge ring unchanged. Both start-up switches go into cron automatically after your next commit and push.
- **2026-10-17 17:40Z — test J4: a start-up fix that works.** A new start-up that lets the wind change on all four edges brings the 12 km forecast above 400 hPa to the level of persistence at +12 h (22.0 against 26.0 m/s for the current start-up), keeps the jet, and keeps the clean edges and pressure of the current one; 2 m temperature is 0.06 K better, 10 m wind mixed (u 0.19 better, v 0.12 worse). It is opt-in and not yet in cron.
- **2026-10-17 06:10Z — test J3: the start-up is the main source of the error aloft.** With the old (pre-E4) start-up the 12 km forecast comes within 3-6 % of persistence above 400 hPa (the current one is 18-24 % worse) and the 10 m wind improves by 0.24 m/s, but the pressure ring at the edges comes back (3.5 against 2.3) with a +2.4 hPa pressure bias. A variant that only removes the net inflow evenly changed little. Neither start-up is right yet; production is unchanged.
- **2026-10-15 18:30Z — correction: the sponge is NOT the cause.** Test J2 changed the 12 km upper boundary four ways (control, a thinner sponge, a sponge that follows the wind, a radiative lid); none helped aloft (all 1-8 % worse than the control), and the radiative lid ran clean on all six forecasts. The forecast's error aloft is made in its first hour: the start-up's divergence removal pushes each level's net inflow out through the north and east edges, adding about +15 m/s of southerly wind at 250-300 hPa (new problem P-83). The A3 analysis setting is in cron from the 19:45Z cycle.
- **2026-10-15 ~14:00Z — cause found, test J2 queued.** The 12 km model's wind sponge holds 206-299 hPa at the starting winds, so its forecasts cannot move the jet; above 400 hPa they are worse than persistence (24.2 against 21.1 m/s at +12 h). J2 compares four upper-boundary settings on six forecasts; it starts when the 13:45Z cycle finishes and should be done before 19:45Z.
- **2026-10-15 04:05Z — test J1.** Leaving the soundings outside the domain out of the analysis lowers the jet by about 20 m/s but does not stop it growing. You chose to adopt it anyway (with a 300 km length scale) as a mitigation: it goes into cron after your next push.
- **2026-10-15 — the analysed jet is too strong (P-82).** The 12 km analysis had 138 m/s at 200 hPa on 15 October 00Z; the strongest sounding was 69 m/s. Because the 3 km time step follows the fastest wind, it fell from 25.7 to 16.8 s, and every 3 km cycle since 14 October 12Z has hit its time limit, at 18.9-23.8 h. The 15 October 00Z cycle stopped at 18.9 h because my test J1 ran alongside it; tests now wait for gaps between cycles.
- **2026-10-15 04:27Z — simple ice is in cron.** On your commit 0e17989 the C tests passed 32/32 and `NWP_CAM_ICE=1` went into the crontab; the 06Z cycle was the first with ice. On the 13 October case (test R3) it raised hourly rain skill (ETS at 0.25 mm 0.077 -> 0.116) and cut the Bancroft maximum from 411 to 307 mm, still far above the 28 mm the nearest gauge measured (P-81 stays open).
- **2026-10-14 07:15Z — R2 (simple ice): September rain skill +52 % (ETS 0.023 -> 0.035), no cost to T/wind/dewpoint; the Bancroft extreme only -12 %.** Gauge check: CWRK near Bancroft measured 28 mm where the cron 3 km forecast 333 mm. Next suspect: no convection scheme at 12 km. Asking you whether to switch ice on in cron.
- **2026-10-14 01:30Z — R1b mixed, not adopted.** Fading the edge humidity toward the domain mean cut the Bancroft case (217 -> 93 mm at 12 km) but doubled another (10-12 18Z: 222 -> 605 mm) by moistening dry edges. Side finding: September dewpoint error improved 2.72 -> 2.52 K. R2 (simple ice) is running now.

## Experiments (active in the last 24 h)

_None active._

## Operational cron cycles (last 3 days)

| cycle | started (UTC) | script | wall (min) | status |
|---|---|---|---|---|
| 2026-12-04T18Z | 12-04 19:45 | cam_cycle.sh | 134.5 | 0 |
| 2026-12-04T18Z | 12-04 21:59 | maps_3km | 10.1 | 0 |
| 2026-12-05T00Z | 12-05 01:45 | daily.sh | 17.2 | 0 |
| 2026-12-05T00Z | 12-05 01:45 | cam_cycle.sh | 134.5 | 0 |
| 2026-12-05T00Z | 12-05 03:59 | maps_3km | 10.1 | 0 |
| 2026-12-05T06Z | 12-05 07:45 | daily.sh | 16.9 | 0 |
| 2026-12-05T06Z | 12-05 07:45 | cam_cycle.sh | 145.0 | 0 |
| 2026-12-05T06Z | 12-05 10:10 | maps_3km | 10.1 | 0 |
| 2026-12-05T12Z | 12-05 13:45 | daily.sh | 16.9 | 0 |
| 2026-12-05T12Z | 12-05 13:45 | cam_cycle.sh | 134.1 | 0 |
| 2026-12-05T12Z | 12-05 15:59 | maps_3km | 10.2 | 0 |
| 2026-12-05T18Z | 12-05 19:45 | daily.sh | 16.9 | 0 |

## Server

- load average 18.88 / 20.13 / 19.71 (104 logical CPUs)
- memory available 366 of 394 GB
- next cron cycle 01:45Z (in 265 min)

| running forecast | grid | latest progress |
|---|---|---|
| 20261205_18 | 3 km | step 2177/3384 t+15.44 h 0.5 steps/s elapsed 68.7 min ETA 38.1 min |

