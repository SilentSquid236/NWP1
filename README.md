# NWP1 status — 2027-01-02 21:30Z

Rebuilt every 10 min on the school server from NWP1's own logs. Times are UTC. If this time is more than ~20 min old, the server or its cron is not running.

## Attention

- verification is behind: see Forecast skill
- cron 2027-01-02T00 cam_cycle.sh status 2
- cron 2027-01-02T06 cam_cycle.sh status 2

## Forecast skill against live observations

Scored from ASOS observations by `tools/scoreboard.py`, 2027-01-02 17:42Z. Each forecast is compared with two persistence forecasts built from the same observations: **P0** holds each station's value at the start time; **P24** uses the value 24 h before the valid time. Skill = 1 − MSE(model) / MSE(best of P0, P24): above 0 the model beats both.

**Verification is behind:** 12 km: newest verified run is 300 h old; 3 km: newest verified run is 300 h old; 12 km dry run (overlap): newest verified run is 300 h old

### 12 km — 27 cycles to 12-21 06Z (newest verified run started 300 h ago)

| variable | lead | n | model RMSE | bias | P0 | P24 | skill vs best persistence |
|---|---|---|---|---|---|---|---|
| 2 m temperature (K) | 1–6 h | 49761 | 1.90 | -0.22 | 2.37 | 5.84 | 0.36 |
| 2 m temperature (K) | 7–12 h | 48091 | 2.14 | -0.37 | 4.23 | 5.67 | 0.74 |
| 2 m temperature (K) | 13–18 h | 47098 | 2.27 | -0.40 | 5.19 | 5.67 | 0.81 |
| 2 m temperature (K) | 19–24 h | 47654 | 2.40 | -0.46 | 5.53 | 5.67 | 0.81 |
| 2 m dewpoint (K) | 1–6 h | 49495 | 2.15 | -0.68 | 1.88 | 7.30 | -0.31 |
| 2 m dewpoint (K) | 7–12 h | 47818 | 2.48 | -0.57 | 3.70 | 7.14 | 0.55 |
| 2 m dewpoint (K) | 13–18 h | 46819 | 2.50 | -0.36 | 5.21 | 6.96 | 0.77 |
| 2 m dewpoint (K) | 19–24 h | 47401 | 2.53 | -0.32 | 6.34 | 6.79 | 0.84 |
| 10 m wind (vector) (m/s) | 1–6 h | 43390 | 3.08 | 0.01 | 2.54 | 4.90 | -0.47 |
| 10 m wind (vector) (m/s) | 7–12 h | 41618 | 2.83 | -0.02 | 3.73 | 4.98 | 0.42 |
| 10 m wind (vector) (m/s) | 13–18 h | 40819 | 2.73 | -0.08 | 4.39 | 4.94 | 0.61 |
| 10 m wind (vector) (m/s) | 19–24 h | 41839 | 2.70 | -0.08 | 4.82 | 4.90 | 0.69 |
| sea-level pressure (hPa) | 1–6 h | 34106 | 2.97 | -0.14 | 2.61 | 11.34 | -0.29 |
| sea-level pressure (hPa) | 7–12 h | 33297 | 1.31 | -0.27 | 5.88 | 11.32 | 0.95 |
| sea-level pressure (hPa) | 13–18 h | 32844 | 1.27 | -0.30 | 8.53 | 11.26 | 0.98 |
| sea-level pressure (hPa) | 19–24 h | 33325 | 1.31 | -0.27 | 10.51 | 11.16 | 0.98 |

2 m temperature by cycle, 1–24 h (12 km): model RMSE / P24 RMSE (K)

12-18 00Z 2.0/3.4 better; 12-18 06Z 2.5/3.3 better; 12-19 00Z 2.0/3.5 better; 12-19 06Z 1.8/3.6 better; 12-19 12Z 2.0/3.7 better; 12-19 18Z 2.1/3.9 better; 12-20 00Z 2.0/4.3 better; 12-20 06Z 2.4/4.6 better; 12-20 12Z 3.1/4.9 better; 12-20 18Z 2.2/5.2 better; 12-21 00Z 2.5/5.0 better; 12-21 06Z 2.3/4.7 better

### 3 km — 26 cycles to 12-21 06Z (newest verified run started 300 h ago)

| variable | lead | n | model RMSE | bias | P0 | P24 | skill vs best persistence |
|---|---|---|---|---|---|---|---|
| 2 m temperature (K) | 1–6 h | 45134 | 2.02 | -0.35 | 2.37 | 6.02 | 0.27 |
| 2 m temperature (K) | 7–12 h | 41392 | 2.50 | -0.53 | 4.31 | 5.90 | 0.66 |
| 2 m temperature (K) | 13–18 h | 36748 | 2.62 | -0.54 | 5.33 | 6.03 | 0.76 |
| 2 m temperature (K) | 19–24 h | 21033 | 2.94 | -0.96 | 5.28 | 5.43 | 0.69 |
| 2 m dewpoint (K) | 1–6 h | 44884 | 2.28 | -0.74 | 1.89 | 7.52 | -0.45 |
| 2 m dewpoint (K) | 7–12 h | 41120 | 2.68 | -0.66 | 3.75 | 7.36 | 0.49 |
| 2 m dewpoint (K) | 13–18 h | 36466 | 2.64 | -0.35 | 5.45 | 7.35 | 0.77 |
| 2 m dewpoint (K) | 19–24 h | 20878 | 2.92 | 0.03 | 5.69 | 6.29 | 0.74 |
| 10 m wind (vector) (m/s) | 1–6 h | 39542 | 3.13 | 0.05 | 2.57 | 4.96 | -0.48 |
| 10 m wind (vector) (m/s) | 7–12 h | 35851 | 2.87 | -0.04 | 3.79 | 5.09 | 0.43 |
| 10 m wind (vector) (m/s) | 13–18 h | 31934 | 2.79 | -0.12 | 4.41 | 5.06 | 0.60 |
| 10 m wind (vector) (m/s) | 19–24 h | 18411 | 2.58 | -0.21 | 4.33 | 4.42 | 0.65 |
| sea-level pressure (hPa) | 1–6 h | 31381 | 3.15 | -0.22 | 2.73 | 11.78 | -0.34 |
| sea-level pressure (hPa) | 7–12 h | 29000 | 1.53 | -0.50 | 6.04 | 11.88 | 0.94 |
| sea-level pressure (hPa) | 13–18 h | 25828 | 1.56 | -0.61 | 8.71 | 11.77 | 0.97 |
| sea-level pressure (hPa) | 19–24 h | 14677 | 1.48 | -0.70 | 8.95 | 9.50 | 0.97 |

2 m temperature by cycle, 1–24 h (3 km): model RMSE / P24 RMSE (K)

12-17 18Z 2.5/3.9 better; 12-18 00Z 1.9/4.1 better; 12-18 06Z 2.5/3.6 better; 12-19 06Z 2.1/3.7 better; 12-19 12Z 2.7/4.0 better; 12-19 18Z 2.7/4.2 better; 12-20 00Z 2.4/4.3 better; 12-20 06Z 2.9/4.6 better; 12-20 12Z 3.7/4.9 better; 12-20 18Z 2.3/5.3 better; 12-21 00Z 2.8/5.0 better; 12-21 06Z 2.5/4.7 better

### 12 km dry run (overlap) — 27 cycles to 12-21 06Z (newest verified run started 300 h ago)

| variable | lead | n | model RMSE | bias | P0 | P24 | skill vs best persistence |
|---|---|---|---|---|---|---|---|
| 2 m temperature (K) | 1–6 h | 49761 | 2.32 | -0.35 | 2.37 | 5.84 | 0.05 |
| 2 m temperature (K) | 7–12 h | 48091 | 3.15 | -0.33 | 4.23 | 5.67 | 0.45 |
| 2 m temperature (K) | 13–18 h | 47098 | 3.97 | -0.17 | 5.19 | 5.67 | 0.41 |
| 2 m temperature (K) | 19–24 h | 47654 | 4.84 | 0.01 | 5.53 | 5.67 | 0.23 |
| 10 m wind (vector) (m/s) | 1–6 h | 43390 | 3.45 | -0.58 | 2.54 | 4.90 | -0.84 |
| 10 m wind (vector) (m/s) | 7–12 h | 41618 | 3.97 | -0.49 | 3.73 | 4.98 | -0.13 |
| 10 m wind (vector) (m/s) | 13–18 h | 40819 | 4.17 | -0.60 | 4.39 | 4.94 | 0.10 |
| 10 m wind (vector) (m/s) | 19–24 h | 41839 | 4.27 | -0.56 | 4.82 | 4.90 | 0.21 |
| sea-level pressure (hPa) | 1–6 h | 34106 | 3.69 | 0.89 | 2.61 | 11.34 | -1.00 |
| sea-level pressure (hPa) | 7–12 h | 33297 | 5.65 | 1.63 | 5.88 | 11.32 | 0.08 |
| sea-level pressure (hPa) | 13–18 h | 32844 | 7.55 | 2.01 | 8.53 | 11.26 | 0.22 |
| sea-level pressure (hPa) | 19–24 h | 33325 | 9.11 | 1.79 | 10.51 | 11.16 | 0.25 |

2 m temperature by cycle, 1–24 h (12 km dry run (overlap)): model RMSE / P24 RMSE (K)

12-18 00Z 2.7/3.4 better; 12-18 06Z 3.3/3.3 **worse**; 12-19 00Z 2.4/3.5 better; 12-19 06Z 2.2/3.6 better; 12-19 12Z 3.0/3.7 better; 12-19 18Z 2.9/3.9 better; 12-20 00Z 3.4/4.3 better; 12-20 06Z 4.7/4.6 **worse**; 12-20 12Z 4.5/4.9 better; 12-20 18Z 2.7/5.2 better; 12-21 00Z 3.2/5.0 better; 12-21 06Z 3.3/4.7 better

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
| 2027-01-01T18Z | 01-01 19:45 | cam_cycle.sh | 155.6 | 2 ⚠ |
| 2027-01-01T18Z | 01-01 22:20 | maps_3km | 6.3 | 0 |
| 2027-01-02T00Z | 01-02 01:45 | daily.sh | 19.0 | 0 |
| 2027-01-02T00Z | 01-02 01:45 | cam_cycle.sh | 154.9 | 2 ⚠ |
| 2027-01-02T00Z | 01-02 04:19 | maps_3km | 7.1 | 0 |
| 2027-01-02T06Z | 01-02 07:45 | daily.sh | 18.2 | 0 |
| 2027-01-02T06Z | 01-02 07:45 | cam_cycle.sh | 155.4 | 2 ⚠ |
| 2027-01-02T06Z | 01-02 10:20 | maps_3km | 8.3 | 0 |
| 2027-01-02T12Z | 01-02 13:45 | daily.sh | 19.3 | 0 |
| 2027-01-02T12Z | 01-02 13:45 | cam_cycle.sh | 137.5 | 0 |
| 2027-01-02T12Z | 01-02 16:02 | maps_3km | 9.9 | 0 |
| 2027-01-02T18Z | 01-02 19:45 | daily.sh | 18.6 | 0 |

## Server

- load average 19.84 / 19.90 / 19.74 (104 logical CPUs)
- memory available 366 of 394 GB
- next cron cycle 01:45Z (in 255 min)

| running forecast | grid | latest progress |
|---|---|---|
| 20270102_18 | 3 km | step 2433/3384 t+17.26 h 0.5 steps/s elapsed 77.0 min ETA 30.1 min |

