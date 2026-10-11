# NWP1 status — 2026-12-12 17:50Z

Rebuilt every 10 min on the school server from NWP1's own logs. Times are UTC. If this time is more than ~20 min old, the server or its cron is not running.

## Attention

- cron 2026-12-11T18 cam_cycle.sh status 2

## Forecast skill against live observations

Scored from ASOS observations by `tools/scoreboard.py`, 2026-12-12 17:16Z. Each forecast is compared with two persistence forecasts built from the same observations: **P0** holds each station's value at the start time; **P24** uses the value 24 h before the valid time. Skill = 1 − MSE(model) / MSE(best of P0, P24): above 0 the model beats both.

### 12 km — 29 cycles to 12-11 12Z (newest verified run started 29 h ago)

| variable | lead | n | model RMSE | bias | P0 | P24 | skill vs best persistence |
|---|---|---|---|---|---|---|---|
| 2 m temperature (K) | 1–6 h | 56899 | 2.14 | -0.13 | 3.19 | 5.27 | 0.55 |
| 2 m temperature (K) | 7–12 h | 54683 | 2.46 | -0.28 | 5.26 | 5.27 | 0.78 |
| 2 m temperature (K) | 13–18 h | 51463 | 2.60 | -0.27 | 5.83 | 5.34 | 0.76 |
| 2 m temperature (K) | 19–24 h | 49760 | 2.56 | -0.18 | 5.63 | 5.34 | 0.77 |
| 2 m dewpoint (K) | 1–6 h | 56695 | 2.21 | -0.56 | 2.49 | 6.73 | 0.22 |
| 2 m dewpoint (K) | 7–12 h | 54454 | 2.34 | -0.49 | 4.69 | 6.73 | 0.75 |
| 2 m dewpoint (K) | 13–18 h | 51274 | 2.41 | -0.27 | 6.05 | 6.81 | 0.84 |
| 2 m dewpoint (K) | 19–24 h | 49597 | 2.48 | -0.12 | 6.74 | 6.82 | 0.86 |
| 10 m wind (vector) (m/s) | 1–6 h | 49492 | 2.81 | 0.01 | 2.89 | 6.05 | 0.05 |
| 10 m wind (vector) (m/s) | 7–12 h | 47500 | 2.67 | 0.16 | 4.52 | 6.05 | 0.65 |
| 10 m wind (vector) (m/s) | 13–18 h | 44712 | 2.67 | 0.14 | 5.51 | 6.08 | 0.77 |
| 10 m wind (vector) (m/s) | 19–24 h | 43629 | 2.68 | 0.14 | 6.01 | 6.12 | 0.80 |
| sea-level pressure (hPa) | 1–6 h | 38734 | 2.61 | -1.24 | 3.23 | 12.19 | 0.35 |
| sea-level pressure (hPa) | 7–12 h | 37540 | 1.49 | -0.88 | 7.28 | 12.27 | 0.96 |
| sea-level pressure (hPa) | 13–18 h | 35680 | 1.45 | -0.79 | 10.34 | 12.45 | 0.98 |
| sea-level pressure (hPa) | 19–24 h | 34678 | 1.47 | -0.82 | 12.17 | 12.56 | 0.99 |

2 m temperature by cycle, 1–24 h (12 km): model RMSE / P24 RMSE (K)

12-08 18Z 3.4/3.5 better; 12-09 00Z 2.6/2.8 better; 12-09 06Z 2.6/2.5 **worse**; 12-09 12Z 3.0/2.7 **worse**; 12-09 18Z 3.4/3.0 **worse**; 12-10 00Z 2.3/3.1 better; 12-10 06Z 2.7/3.1 better; 12-10 12Z 2.8/2.9 better; 12-10 18Z 2.2/2.8 better; 12-11 00Z 1.8/2.9 better; 12-11 06Z 2.0/2.8 better; 12-11 12Z 1.9/2.6 better

### 3 km — 29 cycles to 12-11 18Z (newest verified run started 23 h ago)

| variable | lead | n | model RMSE | bias | P0 | P24 | skill vs best persistence |
|---|---|---|---|---|---|---|---|
| 2 m temperature (K) | 1–6 h | 57991 | 2.19 | -0.20 | 3.00 | 5.25 | 0.47 |
| 2 m temperature (K) | 7–12 h | 55643 | 2.66 | -0.37 | 5.13 | 5.25 | 0.73 |
| 2 m temperature (K) | 13–18 h | 52051 | 2.75 | -0.27 | 5.79 | 5.30 | 0.73 |
| 2 m temperature (K) | 19–24 h | 41423 | 2.69 | -0.13 | 5.34 | 5.06 | 0.72 |
| 2 m dewpoint (K) | 1–6 h | 57802 | 2.41 | -0.76 | 2.43 | 6.72 | 0.01 |
| 2 m dewpoint (K) | 7–12 h | 55412 | 2.67 | -0.67 | 4.56 | 6.70 | 0.66 |
| 2 m dewpoint (K) | 13–18 h | 51864 | 2.71 | -0.32 | 5.96 | 6.76 | 0.79 |
| 2 m dewpoint (K) | 19–24 h | 41321 | 2.69 | 0.06 | 6.12 | 6.33 | 0.81 |
| 10 m wind (vector) (m/s) | 1–6 h | 50556 | 2.79 | 0.03 | 2.86 | 6.00 | 0.05 |
| 10 m wind (vector) (m/s) | 7–12 h | 48409 | 2.62 | 0.19 | 4.48 | 5.96 | 0.66 |
| 10 m wind (vector) (m/s) | 13–18 h | 45255 | 2.61 | 0.16 | 5.50 | 6.05 | 0.77 |
| 10 m wind (vector) (m/s) | 19–24 h | 36300 | 2.49 | 0.15 | 5.49 | 5.63 | 0.79 |
| sea-level pressure (hPa) | 1–6 h | 39506 | 2.82 | -1.42 | 3.25 | 12.18 | 0.25 |
| sea-level pressure (hPa) | 7–12 h | 38247 | 1.70 | -1.11 | 7.34 | 12.32 | 0.95 |
| sea-level pressure (hPa) | 13–18 h | 36080 | 1.61 | -0.98 | 10.41 | 12.60 | 0.98 |
| sea-level pressure (hPa) | 19–24 h | 28787 | 1.58 | -0.99 | 10.98 | 11.57 | 0.98 |

2 m temperature by cycle, 1–24 h (3 km): model RMSE / P24 RMSE (K)

12-09 00Z 2.5/2.8 better; 12-09 06Z 2.9/2.5 **worse**; 12-09 12Z 3.4/2.8 **worse**; 12-09 18Z 3.5/3.0 **worse**; 12-10 00Z 2.4/3.3 better; 12-10 06Z 3.0/3.1 better; 12-10 12Z 3.0/2.9 **worse**; 12-10 18Z 2.3/2.8 better; 12-11 00Z 1.9/2.9 better; 12-11 06Z 2.3/2.8 better; 12-11 12Z 2.1/2.6 better; 12-11 18Z 2.2/2.9 better

### 12 km dry run (overlap) — 29 cycles to 12-11 12Z (newest verified run started 29 h ago)

| variable | lead | n | model RMSE | bias | P0 | P24 | skill vs best persistence |
|---|---|---|---|---|---|---|---|
| 2 m temperature (K) | 1–6 h | 56899 | 2.59 | -0.11 | 3.19 | 5.27 | 0.34 |
| 2 m temperature (K) | 7–12 h | 54683 | 3.97 | -0.13 | 5.26 | 5.27 | 0.43 |
| 2 m temperature (K) | 13–18 h | 51463 | 5.19 | 0.11 | 5.83 | 5.34 | 0.05 |
| 2 m temperature (K) | 19–24 h | 49760 | 5.93 | 0.35 | 5.63 | 5.34 | -0.24 |
| 10 m wind (vector) (m/s) | 1–6 h | 49492 | 3.39 | -0.67 | 2.89 | 6.05 | -0.37 |
| 10 m wind (vector) (m/s) | 7–12 h | 47500 | 4.32 | -0.55 | 4.52 | 6.05 | 0.08 |
| 10 m wind (vector) (m/s) | 13–18 h | 44712 | 5.02 | -0.56 | 5.51 | 6.08 | 0.17 |
| 10 m wind (vector) (m/s) | 19–24 h | 43629 | 5.41 | -0.50 | 6.01 | 6.12 | 0.19 |
| sea-level pressure (hPa) | 1–6 h | 38734 | 4.24 | -0.28 | 3.23 | 12.19 | -0.72 |
| sea-level pressure (hPa) | 7–12 h | 37540 | 7.47 | 0.32 | 7.28 | 12.27 | -0.05 |
| sea-level pressure (hPa) | 13–18 h | 35680 | 10.18 | 0.95 | 10.34 | 12.45 | 0.03 |
| sea-level pressure (hPa) | 19–24 h | 34678 | 11.90 | 1.42 | 12.17 | 12.56 | 0.04 |

2 m temperature by cycle, 1–24 h (12 km dry run (overlap)): model RMSE / P24 RMSE (K)

12-08 18Z 3.6/3.5 **worse**; 12-09 00Z 3.1/2.8 **worse**; 12-09 06Z 3.6/2.5 **worse**; 12-09 12Z 3.9/2.7 **worse**; 12-09 18Z 4.3/3.0 **worse**; 12-10 00Z 2.7/3.1 better; 12-10 06Z 3.4/3.1 **worse**; 12-10 12Z 3.2/2.9 **worse**; 12-10 18Z 3.0/2.8 **worse**; 12-11 00Z 2.5/2.9 better; 12-11 06Z 2.4/2.8 better; 12-11 12Z 2.3/2.6 better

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
| 2026-12-11T18Z | 12-11 19:45 | daily.sh | 31.3 | 0 |
| 2026-12-11T18Z | 12-11 19:45 | cam_cycle.sh | 155.6 | 2 ⚠ |
| 2026-12-11T18Z | 12-11 22:20 | maps_3km | 6.7 | 0 |
| 2026-12-12T00Z | 12-12 01:45 | daily.sh | 19.6 | 0 |
| 2026-12-12T00Z | 12-12 01:45 | cam_cycle.sh | 136.7 | 0 |
| 2026-12-12T00Z | 12-12 04:01 | maps_3km | 9.9 | 0 |
| 2026-12-12T06Z | 12-12 07:45 | daily.sh | 18.9 | 0 |
| 2026-12-12T06Z | 12-12 07:45 | cam_cycle.sh | 133.6 | 0 |
| 2026-12-12T06Z | 12-12 09:58 | maps_3km | 9.8 | 0 |
| 2026-12-12T12Z | 12-12 13:45 | daily.sh | 19.7 | 0 |
| 2026-12-12T12Z | 12-12 13:45 | cam_cycle.sh | 144.5 | 0 |
| 2026-12-12T12Z | 12-12 16:09 | maps_3km | 9.9 | 0 |

## Server

- load average 0.00 / 0.03 / 0.28 (104 logical CPUs)
- memory available 386 of 394 GB
- next cron cycle 19:45Z (in 115 min)
- no forecast running

