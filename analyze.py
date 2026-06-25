from astropy.io import fits
import matplotlib.pyplot as plt
import numpy as np

# ==========================================
# FILES
# ==========================================
lc_file = "AL1_SOLEXS_20260623_SDD2_L1.lc.gz"
pi_file = "AL1_SOLEXS_20260623_SDD2_L1.pi.gz"

# ==========================================
# LIGHT CURVE ANALYSIS
# ==========================================
print("\nReading Light Curve...\n")

hdul = fits.open(lc_file)
hdul.info()

lc_data = hdul[1].data

print("\nColumns in Light Curve:")
print(lc_data.columns)

# Extract columns
time = lc_data["TIME"]
rate = lc_data["COUNTS"]

# ------------------------------------------
# Basic statistics
# ------------------------------------------
avg_rate = np.nanmean(rate)
max_rate = np.nanmax(rate)

print("\nAverage X-ray Count Rate:", avg_rate)
print("Maximum X-ray Count Rate:", max_rate)

# ------------------------------------------
# Peak flare detection
# ------------------------------------------
peak_index = np.nanargmax(rate)
peak_time = time[peak_index]
peak_rate = rate[peak_index]

print("\nPeak flare detected at time:", peak_time)
print("Peak flare intensity:", peak_rate)

# ------------------------------------------
# Flare duration estimation
# Threshold = 2x average
# ------------------------------------------
threshold = avg_rate * 2

flare_times = time[rate > threshold]

if len(flare_times) > 0:
    flare_start = flare_times[0]
    flare_end = flare_times[-1]
    flare_duration = flare_end - flare_start

    print("\nFlare Start:", flare_start)
    print("Flare End:", flare_end)
    print("Flare Duration:", flare_duration)
else:
    print("\nNo significant flare detected.")

# ==========================================
# SPECTRUM ANALYSIS
# ==========================================
print("\nReading Spectrum...\n")

hdul = fits.open(pi_file)
hdul.info()

pi_data = hdul[1].data

print("\nColumns in Spectrum:")
print(pi_data.columns)

# Extract columns
# CHANNEL and COUNTS are 2D: shape (86400 rows, 340 channels)
# Take channels from first row; sum counts across all time rows
channel = pi_data["CHANNEL"][0]          # 1D array of 340 channel indices
counts = np.nansum(pi_data["COUNTS"], axis=0)  # sum over all time bins → 1D (340,)

# ------------------------------------------
# Peak energy channel
# ------------------------------------------
peak_energy_index = np.nanargmax(counts)
peak_channel = channel[peak_energy_index]
peak_counts = counts[peak_energy_index]

print("\nPeak Energy Channel:", peak_channel)
print("Peak Photon Count:", peak_counts)

# ------------------------------------------
# Total flare strength proxy
# ------------------------------------------
total_counts = np.nansum(counts)
avg_counts = np.nanmean(counts)

print("\nTotal Photon Counts (Energy Proxy):", total_counts)

# ==========================================
# COMBINED FIGURE — all 3 panels together
# ==========================================
window = 5
rate_clean = np.where(np.isnan(rate), 0, rate)
smoothed_rate = np.convolve(rate_clean, np.ones(window) / window, mode='valid')

fig, axes = plt.subplots(3, 1, figsize=(14, 15))
fig.suptitle("Aditya-L1 SOLEXS Analysis  |  2026-06-23", fontsize=16, fontweight='bold', y=0.98)

# --- Panel 1: Raw Light Curve ---
ax1 = axes[0]
ax1.plot(time, rate, color='steelblue', linewidth=0.8, label='X-ray Count Rate')
ax1.axhline(avg_rate, color='orange', linestyle='--', linewidth=1.2,
            label=f'Average: {avg_rate:.2f} cts/s')
ax1.axhline(max_rate, color='red', linestyle=':', linewidth=1.2,
            label=f'Peak: {max_rate:.2f} cts/s')
ax1.scatter(peak_time, peak_rate, color='red', s=80, zorder=5, label=f'Peak flare @ t={peak_time:.0f}')
ax1.set_xlabel("Time (s)")
ax1.set_ylabel("X-ray Count Rate (cts/s)")
ax1.set_title("Raw Light Curve")
ax1.legend(fontsize=9)
ax1.grid(True, alpha=0.4)

# --- Panel 2: Smoothed Light Curve ---
ax2 = axes[1]
ax2.plot(time[:len(smoothed_rate)], smoothed_rate, color='mediumseagreen', linewidth=0.9,
         label=f'Smoothed (window={window})')
ax2.axhline(avg_rate, color='orange', linestyle='--', linewidth=1.2,
            label=f'Average: {avg_rate:.2f} cts/s')
ax2.axhline(max_rate, color='red', linestyle=':', linewidth=1.2,
            label=f'Peak: {max_rate:.2f} cts/s')
ax2.set_xlabel("Time (s)")
ax2.set_ylabel("Smoothed Count Rate (cts/s)")
ax2.set_title("Smoothed Light Curve")
ax2.legend(fontsize=9)
ax2.grid(True, alpha=0.4)

# --- Panel 3: Energy Spectrum ---
ax3 = axes[2]
ax3.plot(channel, counts, color='mediumpurple', linewidth=0.9, label='Summed Spectrum')
ax3.axhline(avg_counts, color='orange', linestyle='--', linewidth=1.2,
            label=f'Average: {avg_counts:.1f} cts')
ax3.scatter(peak_channel, peak_counts, color='red', s=80, zorder=5,
            label=f'Peak: ch {peak_channel}, {peak_counts:.0f} cts')
ax3.annotate(f'Peak\nch={peak_channel}', xy=(peak_channel, peak_counts),
             xytext=(peak_channel + 10, peak_counts * 0.9),
             arrowprops=dict(arrowstyle='->', color='red'), fontsize=8, color='red')
ax3.set_xlabel("Energy Channel")
ax3.set_ylabel("Photon Counts")
ax3.set_title("Energy Spectrum (summed over all time bins)")
ax3.legend(fontsize=9)
ax3.grid(True, alpha=0.4)

plt.tight_layout(rect=[0, 0, 1, 0.97])
plt.show()

print("\nAnalysis Complete.")