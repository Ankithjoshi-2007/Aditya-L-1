# Explanation of analyze.py
## Aditya-L1 SOLEXS Data Analysis Script

---

## What Does This Script Do?

This script analyses real X-ray data from **Aditya-L1**, India's first solar observatory satellite,
launched by ISRO. It reads two data files captured by the **SOLEXS** (Solar Low Energy X-ray Spectrometer)
instrument and produces scientific plots to study solar X-ray activity and flares.

---

## Libraries Used

```python
from astropy.io import fits   # Reads FITS files (standard astronomy data format)
import matplotlib.pyplot as plt  # Creates plots and graphs
import numpy as np            # Numerical calculations (mean, max, etc.)
```

| Library | Purpose |
|---------|---------|
| `astropy` | NASA/ESA standard library for astronomy — reads `.fits` / `.lc` / `.pi` files |
| `matplotlib` | Plotting library — draws all the graphs |
| `numpy` | Fast math on large arrays — used for statistics and signal processing |

---

## Input Files

```python
lc_file = "AL1_SOLEXS_20260623_SDD2_L1.lc.gz"
pi_file = "AL1_SOLEXS_20260623_SDD2_L1.pi.gz"
```

| File | Type | Contents |
|------|------|----------|
| `.lc.gz` | Light Curve file | X-ray count rate recorded every second over 24 hours (86,400 rows) |
| `.pi.gz` | Spectrum (PI) file | X-ray energy spectrum — counts at 340 energy channels, recorded every second |

Both files are **gzip-compressed FITS** format. `astropy` decompresses and reads them automatically.

---

## PART 1 — Light Curve Analysis

### Opening the File

```python
hdul = fits.open(lc_file)
hdul.info()
lc_data = hdul[1].data
```

- `fits.open()` opens the FITS file. It returns an **HDU List** (Header Data Unit List) —
  a list of data blocks inside the file.
- `hdul[1]` is the second block (index 1), which contains the actual data table.
- `hdul[1].data` extracts the table rows.

The file has **86,400 rows** (one per second in a day) and **2 columns**:
- `TIME` — timestamp in seconds
- `COUNTS` — X-ray photon count at that second

---

### Extracting Data

```python
time = lc_data["TIME"]
rate = lc_data["COUNTS"]
```

Pulls out the TIME and COUNTS columns as NumPy arrays.

> **Note:** Some values in `COUNTS` are `NaN` (Not a Number) — these are missing or bad data
> points. All statistics use `nan`-safe functions to ignore them.

---

### Basic Statistics

```python
avg_rate = np.nanmean(rate)   # Average, ignoring NaN values
max_rate = np.nanmax(rate)    # Maximum, ignoring NaN values
```

- `np.nanmean` computes the mean while skipping any `NaN` entries.
- Result: **Average = 28.47 counts/s**, **Maximum = 500 counts/s**

---

### Peak Flare Detection

```python
peak_index = np.nanargmax(rate)   # Index of the highest count value
peak_time  = time[peak_index]     # Time at which the peak occurred
peak_rate  = rate[peak_index]     # Count rate at the peak
```

- `np.nanargmax` finds the position (index) of the largest value, skipping NaN.
- This identifies the **exact second** when the solar flare was most intense.
- Result: Peak at **t = 1782257130 s**, intensity = **500 counts/s**

---

### Flare Duration Estimation

```python
threshold   = avg_rate * 2           # 2× the average = "flare threshold"
flare_times = time[rate > threshold] # All times where count rate exceeded threshold
```

- A **solar flare** is identified as any period where the X-ray rate exceeds **2× the background average**.
- `time[rate > threshold]` uses boolean indexing — it selects only those time values
  where the condition is True.
- The flare **start** is the first time above threshold, **end** is the last.

Result:
- Flare Start: **1782238888 s**
- Flare End:   **1782259199 s**
- Flare Duration: **20,311 s (~5.6 hours)**

---

## PART 2 — Spectrum Analysis

### Opening the Spectrum File

```python
hdul    = fits.open(pi_file)
pi_data = hdul[1].data
```

The spectrum file has **86,400 rows × 6 columns**. The important ones are:
- `CHANNEL` — array of 340 energy channel indices (same for every row)
- `COUNTS`  — array of 340 photon counts (one per channel, per second)

> **Key Detail:** `CHANNEL` and `COUNTS` are **2D arrays** — each row contains a full
> 340-element spectrum for that second.

---

### Collapsing 2D → 1D Spectrum

```python
channel = pi_data["CHANNEL"][0]               # Take channel list from first row (same for all rows)
counts  = np.nansum(pi_data["COUNTS"], axis=0) # Sum counts across all 86,400 time rows
```

- `pi_data["CHANNEL"][0]` — channels are the same in every row, so we just take the first row.
- `np.nansum(..., axis=0)` — adds up the counts at each energy channel across the entire day,
  giving us the **total integrated spectrum** — a 1D array of 340 values.

---

### Peak Energy Channel

```python
peak_energy_index = np.nanargmax(counts)
peak_channel      = channel[peak_energy_index]
peak_counts       = counts[peak_energy_index]
```

- Finds which energy channel had the **most photons** across the whole observation.
- Result: **Channel 38**, with **323,465 total counts**
- Channel 38 corresponds to a specific X-ray energy band detected by the SDD sensor.

---

### Total Counts

```python
total_counts = np.nansum(counts)   # Sum of all 340 channels = total photons detected
avg_counts   = np.nanmean(counts)  # Average counts per channel
```

- **Total: 4,995,172 photons** — a proxy for the total X-ray energy output of the flare.

---

## PART 3 — Combined Plot

```python
fig, axes = plt.subplots(3, 1, figsize=(14, 15))
```

Creates **one figure** with **3 stacked panels** (subplots arranged vertically).

### Panel 1 — Raw Light Curve
- Blue line: raw X-ray count rate over time
- Orange dashed line: average count rate
- Red dotted line: peak count rate
- Red dot: exact moment of peak flare

### Panel 2 — Smoothed Light Curve
```python
rate_clean    = np.where(np.isnan(rate), 0, rate)  # Replace NaN with 0
smoothed_rate = np.convolve(rate_clean, np.ones(window)/window, mode='valid')
```
- `np.where` replaces NaN values with 0 so convolution doesn't break.
- `np.convolve` applies a **5-point moving average** — this smooths out noise
  and makes the flare shape clearer.
- Same average and peak reference lines as Panel 1.

### Panel 3 — Energy Spectrum
- Purple line: total photon counts at each of 340 energy channels
- Orange dashed line: average counts per channel
- Red dot + arrow annotation: peak energy channel (ch 38)

```python
ax3.annotate(f'Peak\nch={peak_channel}', xy=(peak_channel, peak_counts),
             xytext=(peak_channel + 10, peak_counts * 0.9),
             arrowprops=dict(arrowstyle='->', color='red'))
```
- `ax3.annotate` draws a label with an arrow pointing to the peak channel on the spectrum.

---

## Summary of Results

| Measurement | Value |
|-------------|-------|
| Average X-ray Count Rate | **28.47 counts/s** |
| Peak X-ray Count Rate | **500 counts/s** |
| Peak-to-Average Ratio | **~17.6× background** |
| Peak Flare Time | 1782257130 s |
| Flare Duration | **~5.6 hours** |
| Peak Energy Channel | **Channel 38** |
| Peak Channel Counts | **323,465** |
| Total Photon Counts | **4,995,172** |

---

## Data Flow Diagram

```
.lc.gz file                        .pi.gz file
    |                                   |
fits.open()                        fits.open()
    |                                   |
hdul[1].data                       hdul[1].data
    |                                   |
TIME, COUNTS columns         CHANNEL[0], nansum(COUNTS, axis=0)
(86400 × 1D)                       (1D, 340 channels)
    |                                   |
nanmean / nanmax               nanargmax → peak channel
nanargmax → peak time          nansum → total counts
2x avg → flare mask                     |
    |                                   |
    +-----------------------------------+
                    |
            plt.subplots(3,1)
            Panel 1: Raw LC
            Panel 2: Smoothed LC
            Panel 3: Spectrum
                    |
               plt.show()
```
