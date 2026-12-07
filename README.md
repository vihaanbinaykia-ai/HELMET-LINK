# HELMET-LINK External Dashboard

This dashboard is hosted by the laptop, not by the helmet. The XIAO remains
connected by USB and keeps all raw events and spectra in PSRAM. The laptop
forwards browser requests over serial, so a phone may use the dashboard when
it joins the same Wi-Fi network as the laptop.

Run from this folder:

```powershell
py -3 .\server.py --port COM3
```

Or double-click `Start_HELMET_LINK_Dashboard.bat`. Keep that window open only
while using the dashboard. The helmet still records events while the bridge is
closed, but the browser cannot inspect or download them until it is running.

Open `http://localhost:8765` on the laptop. For a phone, use the second URL
printed by the program. Windows may ask once to allow Python through its
private-network firewall; allow private networks only.

The CSV action remains important: it exports signed shell and liner axes,
timestamps, supplementary IMU axes, raw quality flags, and the calculated
metrics. The visual dashboard is for live review; CSV is the reproducible
record for later analysis.
