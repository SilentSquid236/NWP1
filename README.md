# NWP1 status — 2026-12-06 17:10Z

Rebuilt every 10 min on the school server from NWP1's own logs. Times are UTC. If this time is more than ~20 min old, the server or its cron is not running.

## Attention

- cron 2026-12-06T00 cam_cycle.sh status 2
- cron 2026-12-06T12 cam_cycle.sh status 2

## Forecast skill against live observations

Scored from ASOS observations by `tools/scoreboard.py`, 2026-12-06 11:21Z. Each forecast is compared with two persistence forecasts built from the same observations: **P0** holds each station's value at the start time; **P24** uses the value 24 h before the valid time. Skill = 1 − MSE(model) / MSE(best of P0, P24): above 0 the model beats both.

### 12 km — 28 cycles to 12-05 06Z (newest verified run started 29 h ago)

| variable | lead | n | model RMSE | bias | P0 | P24 | skill vs best persistence |
|---|---|---|---|---|---|---|---|
| 2 m temperature (K) | 1–6 h | 55503 | 2.22 | -0.19 | 3.50 | 4.47 | 0.60 |
| 2 m temperature (K) | 7–12 h | 53989 | 2.68 | -0.38 | 5.65 | 4.57 | 0.66 |
| 2 m temperature (K) | 13–18 h | 52682 | 2.78 | -0.41 | 5.95 | 4.65 | 0.64 |
| 2 m temperature (K) | 19–24 h | 52772 | 2.61 | -0.52 | 5.13 | 4.66 | 0.69 |
| 2 m dewpoint (K) | 1–6 h | 55574 | 1.93 | -0.39 | 2.13 | 5.66 | 0.19 |
| 2 m dewpoint (K) | 7–12 h | 54051 | 2.20 | -0.11 | 3.90 | 5.75 | 0.68 |
| 2 m dewpoint (K) | 13–18 h | 52799 | 2.24 | 0.04 | 5.04 | 5.81 | 0.80 |
| 2 m dewpoint (K) | 19–24 h | 52882 | 2.20 | -0.01 | 5.72 | 5.83 | 0.85 |
| 10 m wind (vector) (m/s) | 1–6 h | 48211 | 2.53 | 0.07 | 2.61 | 4.91 | 0.06 |
| 10 m wind (vector) (m/s) | 7–12 h | 46751 | 2.43 | 0.11 | 3.92 | 4.91 | 0.62 |
| 10 m wind (vector) (m/s) | 13–18 h | 45794 | 2.36 | 0.13 | 4.69 | 4.90 | 0.75 |
| 10 m wind (vector) (m/s) | 19–24 h | 46224 | 2.35 | 0.15 | 4.98 | 4.98 | 0.78 |
| sea-level pressure (hPa) | 1–6 h | 38318 | 2.31 | -0.92 | 2.75 | 9.96 | 0.30 |
| sea-level pressure (hPa) | 7–12 h | 37608 | 1.26 | -0.65 | 6.18 | 10.16 | 0.96 |
| sea-level pressure (hPa) | 13–18 h | 37045 | 1.14 | -0.53 | 8.66 | 10.34 | 0.98 |
| sea-level pressure (hPa) | 19–24 h | 37253 | 1.16 | -0.49 | 10.09 | 10.37 | 0.99 |

2 m temperature by cycle, 1–24 h (12 km): model RMSE / P24 RMSE (K)

12-02 12Z 3.2/3.2 **worse**; 12-02 18Z 3.6/3.6 **worse**; 12-03 00Z 3.1/4.3 better; 12-03 06Z 3.8/5.4 better; 12-03 12Z 3.8/5.8 better; 12-03 18Z 3.2/5.6 better; 12-04 00Z 2.7/5.3 better; 12-04 06Z 2.7/4.7 better; 12-04 12Z 3.6/5.0 better; 12-04 18Z 2.1/5.4 better; 12-05 00Z 2.2/5.4 better; 12-05 06Z 1.9/5.0 better

### 3 km — 28 cycles to 12-05 06Z (newest verified run started 29 h ago)

| variable | lead | n | model RMSE | bias | P0 | P24 | skill vs best persistence |
|---|---|---|---|---|---|---|---|
| 2 m temperature (K) | 1–6 h | 57081 | 2.40 | -0.42 | 3.49 | 4.47 | 0.53 |
| 2 m temperature (K) | 7–12 h | 55521 | 3.07 | -0.68 | 5.64 | 4.57 | 0.55 |
| 2 m temperature (K) | 13–18 h | 52880 | 3.09 | -0.60 | 5.88 | 4.66 | 0.56 |
| 2 m temperature (K) | 19–24 h | 51673 | 2.85 | -0.69 | 4.91 | 4.60 | 0.62 |
| 2 m dewpoint (K) | 1–6 h | 57156 | 2.03 | -0.55 | 2.13 | 5.66 | 0.09 |
| 2 m dewpoint (K) | 7–12 h | 55584 | 2.41 | -0.15 | 3.90 | 5.75 | 0.62 |
| 2 m dewpoint (K) | 13–18 h | 52981 | 2.51 | 0.10 | 5.05 | 5.82 | 0.75 |
| 2 m dewpoint (K) | 19–24 h | 51745 | 2.50 | 0.00 | 5.72 | 5.82 | 0.81 |
| 10 m wind (vector) (m/s) | 1–6 h | 49674 | 2.54 | 0.08 | 2.61 | 4.92 | 0.06 |
| 10 m wind (vector) (m/s) | 7–12 h | 48165 | 2.41 | 0.10 | 3.92 | 4.92 | 0.62 |
| 10 m wind (vector) (m/s) | 13–18 h | 46112 | 2.35 | 0.11 | 4.72 | 4.94 | 0.75 |
| 10 m wind (vector) (m/s) | 19–24 h | 45312 | 2.33 | 0.13 | 5.06 | 5.06 | 0.79 |
| sea-level pressure (hPa) | 1–6 h | 39389 | 2.40 | -1.03 | 2.75 | 9.98 | 0.24 |
| sea-level pressure (hPa) | 7–12 h | 38634 | 1.45 | -0.81 | 6.19 | 10.17 | 0.94 |
| sea-level pressure (hPa) | 13–18 h | 37140 | 1.33 | -0.67 | 8.75 | 10.44 | 0.98 |
| sea-level pressure (hPa) | 19–24 h | 36431 | 1.33 | -0.63 | 10.27 | 10.56 | 0.98 |

2 m temperature by cycle, 1–24 h (3 km): model RMSE / P24 RMSE (K)

12-02 12Z 3.9/3.2 **worse**; 12-02 18Z 4.0/3.6 **worse**; 12-03 00Z 2.8/3.7 better; 12-03 06Z 4.3/5.4 better; 12-03 12Z 4.4/5.7 better; 12-03 18Z 3.5/5.6 better; 12-04 00Z 2.7/5.3 better; 12-04 06Z 3.1/4.7 better; 12-04 12Z 4.3/5.0 better; 12-04 18Z 2.3/5.4 better; 12-05 00Z 2.4/5.4 better; 12-05 06Z 2.0/5.0 better

### 12 km dry run (overlap) — 28 cycles to 12-05 06Z (newest verified run started 29 h ago)

| variable | lead | n | model RMSE | bias | P0 | P24 | skill vs best persistence |
|---|---|---|---|---|---|---|---|
| 2 m temperature (K) | 1–6 h | 55503 | 2.55 | -0.29 | 3.50 | 4.47 | 0.47 |
| 2 m temperature (K) | 7–12 h | 53989 | 3.69 | -0.57 | 5.65 | 4.57 | 0.35 |
| 2 m temperature (K) | 13–18 h | 52682 | 4.47 | -0.55 | 5.95 | 4.65 | 0.08 |
| 2 m temperature (K) | 19–24 h | 52772 | 4.78 | -0.63 | 5.13 | 4.66 | -0.05 |
| 10 m wind (vector) (m/s) | 1–6 h | 48211 | 2.98 | -0.61 | 2.61 | 4.91 | -0.30 |
| 10 m wind (vector) (m/s) | 7–12 h | 46751 | 3.67 | -0.46 | 3.92 | 4.91 | 0.12 |
| 10 m wind (vector) (m/s) | 13–18 h | 45794 | 4.21 | -0.39 | 4.69 | 4.90 | 0.19 |
| 10 m wind (vector) (m/s) | 19–24 h | 46224 | 4.45 | -0.35 | 4.98 | 4.98 | 0.20 |
| sea-level pressure (hPa) | 1–6 h | 38318 | 3.77 | -1.25 | 2.75 | 9.96 | -0.88 |
| sea-level pressure (hPa) | 7–12 h | 37608 | 6.53 | -1.91 | 6.18 | 10.16 | -0.12 |
| sea-level pressure (hPa) | 13–18 h | 37045 | 8.72 | -2.57 | 8.66 | 10.34 | -0.01 |
| sea-level pressure (hPa) | 19–24 h | 37253 | 10.02 | -3.30 | 10.09 | 10.37 | 0.02 |

2 m temperature by cycle, 1–24 h (12 km dry run (overlap)): model RMSE / P24 RMSE (K)

12-02 12Z 5.1/3.2 **worse**; 12-02 18Z 3.6/3.6 better; 12-03 00Z 4.1/4.3 better; 12-03 06Z 6.3/5.4 **worse**; 12-03 12Z 5.1/5.8 better; 12-03 18Z 4.0/5.6 better; 12-04 00Z 4.0/5.3 better; 12-04 06Z 4.3/4.7 better; 12-04 12Z 5.7/5.0 **worse**; 12-04 18Z 3.8/5.4 better; 12-05 00Z 3.6/5.4 better; 12-05 06Z 3.6/5.0 better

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
| 2026-12-05T18Z | 12-05 19:45 | daily.sh | 16.9 | 0 |
| 2026-12-05T18Z | 12-05 19:45 | cam_cycle.sh | 134.9 | 0 |
| 2026-12-05T18Z | 12-05 21:59 | maps_3km | 10.2 | 0 |
| 2026-12-06T00Z | 12-06 01:45 | daily.sh | 17.0 | 0 |
| 2026-12-06T00Z | 12-06 01:45 | cam_cycle.sh | 154.8 | 2 ⚠ |
| 2026-12-06T00Z | 12-06 04:19 | maps_3km | 9.2 | 0 |
| 2026-12-06T06Z | 12-06 07:45 | daily.sh | 16.9 | 0 |
| 2026-12-06T06Z | 12-06 07:45 | cam_cycle.sh | 134.5 | 0 |
| 2026-12-06T06Z | 12-06 09:59 | maps_3km | 10.0 | 0 |
| 2026-12-06T12Z | 12-06 13:45 | daily.sh | 17.0 | 0 |
| 2026-12-06T12Z | 12-06 13:45 | cam_cycle.sh | 154.2 | 2 ⚠ |
| 2026-12-06T12Z | 12-06 16:19 | maps_3km | 8.4 | 0 |

## Server

- load average 0.00 / 0.00 / 0.43 (104 logical CPUs)
- memory available 385 of 394 GB
- next cron cycle 19:45Z (in 155 min)
- no forecast running

