# NWP1 status — 2026-12-19 18:30Z

Rebuilt every 10 min on the school server from NWP1's own logs. Times are UTC. If this time is more than ~20 min old, the server or its cron is not running.

## Attention

- cron 2026-12-18T18 daily.sh status 1
- cron 2026-12-19T00 cam_cycle.sh status 2

## Forecast skill against live observations

Scored from ASOS observations by `tools/scoreboard.py`, 2026-12-19 17:11Z. Each forecast is compared with two persistence forecasts built from the same observations: **P0** holds each station's value at the start time; **P24** uses the value 24 h before the valid time. Skill = 1 − MSE(model) / MSE(best of P0, P24): above 0 the model beats both.

### 12 km — 29 cycles to 12-18 06Z (newest verified run started 35 h ago)

| variable | lead | n | model RMSE | bias | P0 | P24 | skill vs best persistence |
|---|---|---|---|---|---|---|---|
| 2 m temperature (K) | 1–6 h | 52663 | 2.06 | -0.14 | 2.78 | 5.69 | 0.45 |
| 2 m temperature (K) | 7–12 h | 50463 | 2.44 | -0.29 | 4.79 | 5.69 | 0.74 |
| 2 m temperature (K) | 13–18 h | 47677 | 2.59 | -0.25 | 5.69 | 5.87 | 0.79 |
| 2 m temperature (K) | 19–24 h | 47257 | 2.62 | -0.35 | 5.91 | 5.94 | 0.80 |
| 2 m dewpoint (K) | 1–6 h | 52542 | 2.25 | -0.76 | 1.95 | 7.16 | -0.32 |
| 2 m dewpoint (K) | 7–12 h | 50366 | 2.49 | -0.57 | 3.82 | 7.21 | 0.57 |
| 2 m dewpoint (K) | 13–18 h | 47586 | 2.49 | -0.38 | 5.49 | 7.34 | 0.79 |
| 2 m dewpoint (K) | 19–24 h | 47161 | 2.50 | -0.42 | 6.95 | 7.45 | 0.87 |
| 10 m wind (vector) (m/s) | 1–6 h | 46110 | 3.11 | 0.20 | 2.53 | 4.96 | -0.51 |
| 10 m wind (vector) (m/s) | 7–12 h | 43858 | 2.84 | 0.20 | 3.71 | 5.03 | 0.41 |
| 10 m wind (vector) (m/s) | 13–18 h | 41494 | 2.79 | 0.24 | 4.42 | 5.02 | 0.60 |
| 10 m wind (vector) (m/s) | 19–24 h | 41497 | 2.79 | 0.26 | 4.91 | 5.01 | 0.68 |
| sea-level pressure (hPa) | 1–6 h | 36374 | 3.13 | -0.40 | 2.72 | 12.63 | -0.33 |
| sea-level pressure (hPa) | 7–12 h | 35162 | 1.35 | -0.38 | 6.22 | 12.52 | 0.95 |
| sea-level pressure (hPa) | 13–18 h | 33494 | 1.32 | -0.42 | 9.31 | 12.58 | 0.98 |
| sea-level pressure (hPa) | 19–24 h | 33140 | 1.39 | -0.47 | 11.78 | 12.59 | 0.99 |

2 m temperature by cycle, 1–24 h (12 km): model RMSE / P24 RMSE (K)

12-15 12Z 1.9/6.9 better; 12-15 18Z 1.9/7.8 better; 12-16 00Z 1.8/8.5 better; 12-16 06Z 1.8/8.7 better; 12-16 12Z 1.9/8.5 better; 12-16 18Z 2.2/7.5 better; 12-17 00Z 2.0/5.7 better; 12-17 06Z 2.0/5.5 better; 12-17 12Z 2.6/4.2 better; 12-17 18Z 2.4/3.5 better; 12-18 00Z 2.0/3.4 better; 12-18 06Z 2.5/3.3 better

### 3 km — 29 cycles to 12-18 06Z (newest verified run started 35 h ago)

| variable | lead | n | model RMSE | bias | P0 | P24 | skill vs best persistence |
|---|---|---|---|---|---|---|---|
| 2 m temperature (K) | 1–6 h | 53108 | 2.16 | -0.25 | 2.77 | 5.67 | 0.39 |
| 2 m temperature (K) | 7–12 h | 48567 | 2.72 | -0.46 | 4.80 | 5.73 | 0.68 |
| 2 m temperature (K) | 13–18 h | 40639 | 2.87 | -0.37 | 5.72 | 6.08 | 0.75 |
| 2 m temperature (K) | 19–24 h | 20090 | 3.33 | -0.68 | 5.98 | 6.03 | 0.69 |
| 2 m dewpoint (K) | 1–6 h | 53019 | 2.41 | -0.90 | 1.95 | 7.11 | -0.52 |
| 2 m dewpoint (K) | 7–12 h | 48490 | 2.73 | -0.64 | 3.80 | 7.19 | 0.48 |
| 2 m dewpoint (K) | 13–18 h | 40563 | 2.69 | -0.28 | 5.66 | 7.61 | 0.77 |
| 2 m dewpoint (K) | 19–24 h | 20111 | 2.92 | 0.06 | 6.90 | 7.56 | 0.82 |
| 10 m wind (vector) (m/s) | 1–6 h | 46616 | 3.11 | 0.20 | 2.53 | 4.94 | -0.51 |
| 10 m wind (vector) (m/s) | 7–12 h | 42331 | 2.82 | 0.17 | 3.68 | 5.02 | 0.41 |
| 10 m wind (vector) (m/s) | 13–18 h | 35459 | 2.80 | 0.20 | 4.36 | 5.09 | 0.59 |
| 10 m wind (vector) (m/s) | 19–24 h | 17590 | 2.74 | 0.47 | 4.43 | 4.65 | 0.62 |
| sea-level pressure (hPa) | 1–6 h | 36950 | 3.24 | -0.52 | 2.72 | 12.62 | -0.42 |
| sea-level pressure (hPa) | 7–12 h | 34073 | 1.56 | -0.58 | 6.16 | 12.62 | 0.94 |
| sea-level pressure (hPa) | 13–18 h | 28674 | 1.55 | -0.64 | 9.21 | 12.78 | 0.97 |
| sea-level pressure (hPa) | 19–24 h | 14088 | 1.54 | -0.78 | 10.49 | 11.59 | 0.98 |

2 m temperature by cycle, 1–24 h (3 km): model RMSE / P24 RMSE (K)

12-15 12Z 2.0/6.3 better; 12-15 18Z 2.0/7.5 better; 12-16 00Z 2.0/8.5 better; 12-16 06Z 1.9/8.7 better; 12-16 12Z 1.9/8.4 better; 12-16 18Z 1.9/8.4 better; 12-17 00Z 2.0/6.3 better; 12-17 06Z 1.8/5.9 better; 12-17 12Z 2.7/4.5 better; 12-17 18Z 2.5/3.9 better; 12-18 00Z 1.9/4.1 better; 12-18 06Z 2.5/3.6 better

### 12 km dry run (overlap) — 29 cycles to 12-18 06Z (newest verified run started 35 h ago)

| variable | lead | n | model RMSE | bias | P0 | P24 | skill vs best persistence |
|---|---|---|---|---|---|---|---|
| 2 m temperature (K) | 1–6 h | 52663 | 2.47 | -0.20 | 2.78 | 5.69 | 0.21 |
| 2 m temperature (K) | 7–12 h | 50463 | 3.51 | -0.33 | 4.79 | 5.69 | 0.46 |
| 2 m temperature (K) | 13–18 h | 47677 | 4.45 | -0.28 | 5.69 | 5.87 | 0.39 |
| 2 m temperature (K) | 19–24 h | 47257 | 5.30 | -0.27 | 5.91 | 5.94 | 0.19 |
| 10 m wind (vector) (m/s) | 1–6 h | 46110 | 3.48 | -0.51 | 2.53 | 4.96 | -0.88 |
| 10 m wind (vector) (m/s) | 7–12 h | 43858 | 3.99 | -0.47 | 3.71 | 5.03 | -0.16 |
| 10 m wind (vector) (m/s) | 13–18 h | 41494 | 4.29 | -0.49 | 4.42 | 5.02 | 0.06 |
| 10 m wind (vector) (m/s) | 19–24 h | 41497 | 4.53 | -0.43 | 4.91 | 5.01 | 0.15 |
| sea-level pressure (hPa) | 1–6 h | 36374 | 3.89 | 0.35 | 2.72 | 12.63 | -1.05 |
| sea-level pressure (hPa) | 7–12 h | 35162 | 6.24 | 0.12 | 6.22 | 12.52 | -0.01 |
| sea-level pressure (hPa) | 13–18 h | 33494 | 8.61 | 0.14 | 9.31 | 12.58 | 0.14 |
| sea-level pressure (hPa) | 19–24 h | 33140 | 10.66 | 0.21 | 11.78 | 12.59 | 0.18 |

2 m temperature by cycle, 1–24 h (12 km dry run (overlap)): model RMSE / P24 RMSE (K)

12-15 12Z 3.6/6.9 better; 12-15 18Z 4.8/7.8 better; 12-16 00Z 3.5/8.5 better; 12-16 06Z 3.5/8.7 better; 12-16 12Z 3.5/8.5 better; 12-16 18Z 3.8/7.5 better; 12-17 00Z 3.4/5.7 better; 12-17 06Z 3.4/5.5 better; 12-17 12Z 4.4/4.2 **worse**; 12-17 18Z 2.4/3.5 better; 12-18 00Z 2.7/3.4 better; 12-18 06Z 3.3/3.3 **worse**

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
| 2026-12-18T06Z | 12-18 10:18 | maps_3km | 4.3 | 0 |
| 2026-12-18T12Z | 12-18 13:45 | daily.sh | 4.2 | 1 ⚠ |
| 2026-12-18T18Z | 12-18 19:45 | daily.sh | 4.0 | 1 ⚠ |
| 2026-12-19T00Z | 12-19 01:45 | daily.sh | 17.5 | 0 |
| 2026-12-19T00Z | 12-19 01:45 | cam_cycle.sh | 154.6 | 2 ⚠ |
| 2026-12-19T00Z | 12-19 04:19 | maps_3km | 5.8 | 0 |
| 2026-12-19T06Z | 12-19 07:45 | daily.sh | 17.4 | 0 |
| 2026-12-19T06Z | 12-19 07:45 | cam_cycle.sh | 142.0 | 0 |
| 2026-12-19T06Z | 12-19 10:07 | maps_3km | 9.8 | 0 |
| 2026-12-19T12Z | 12-19 13:45 | daily.sh | 17.7 | 0 |
| 2026-12-19T12Z | 12-19 13:45 | cam_cycle.sh | 137.1 | 0 |
| 2026-12-19T12Z | 12-19 16:02 | maps_3km | 9.8 | 0 |

## Server

- load average 0.00 / 0.00 / 0.00 (104 logical CPUs)
- memory available 387 of 394 GB
- next cron cycle 19:45Z (in 75 min)
- no forecast running

