# -*- coding: utf-8 -*-
import os
import warnings
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
from obspy import UTCDateTime, read
from scipy.signal import spectrogram

# Suppress irrelevant runtime warnings
warnings.filterwarnings("ignore")

# ====================================================
# 1. Figure configuration for Nature single column (89 mm)
# Standard physical size & typography for journal publication
# ====================================================
MM_TO_INCH = 1 / 25.4
PLOT_WIDTH_MM = 89
FIG_W = PLOT_WIDTH_MM * MM_TO_INCH  # Single column width: 89 mm
FIG_H = FIG_W * 0.61                 # Golden ratio aspect ratio

# Global font and style settings following Nature guidelines
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Helvetica", "Arial", "Dejavu Sans"]
plt.rcParams["font.size"] = 8        # Standard font size for journal figures
plt.rcParams["axes.linewidth"] = 0.75
plt.rcParams["xtick.major.width"] = 0.75
plt.rcParams["ytick.major.width"] = 0.75
plt.rcParams["xtick.direction"] = "out"
plt.rcParams["ytick.direction"] = "out"

# ====================================================
# 2. Data and processing parameters
# ====================================================
network = "CH"
station = "LAUCH"
channel = "HHZ"

# Analysis time window (UTC)
start = UTCDateTime("2025-05-28T13:20:00")
end = UTCDateTime("2025-05-28T13:30:00")

SENSITIVITY = 20000    # Instrument sensitivity
AMP_RANGE = (-10, 10)  # Amplitude display range
mseed_path = r"G:\Birch Glacier\数据\地震波数据\BRIA_LAUCH_HHZ_5.28_1_mseed_signal_1_10HZ_V5.mseed"

# ====================================================
# 3. Load and preprocess seismic waveform data
# ====================================================
if not os.path.exists(mseed_path):
    raise FileNotFoundError(f"Data file not found: {mseed_path}")

# Read and trim waveform to target time window
st = read(mseed_path)
st.trim(start, end)
tr = st[0]

# Baseline correction and bandpass filtering
tr.detrend("demean")
tr.detrend("linear")
tr.filter("bandpass", freqmin=1.0, freqmax=30.0, corners=4, zerophase=True)

# Convert raw counts to physical amplitude
tr.data = tr.data / SENSITIVITY

# ====================================================
# 4. Time-frequency analysis using spectrogram
# Zero-padding & high overlap for smooth time-frequency representation
# ====================================================
fs = tr.stats.sampling_rate
nperseg = int(fs * 6.0)    # Length of each segment
noverlap = int(fs * 5.7)   # Overlap between adjacent segments
nfft = nperseg * 4         # Zero-padding for improved frequency resolution

# Compute spectrogram
f, t_spec, Sxx = spectrogram(tr.data, fs=fs, nperseg=nperseg, noverlap=noverlap, nfft=nfft)

# Convert power to decibel scale, avoid log(0)
Sxx_dB = 10 * np.log10(np.clip(Sxx, 1e-11, np.inf))

# Restrict frequency range for visualization
freq_mask = (f >= 1.5) & (f <= 20.0)
f_filtered = f[freq_mask]
Sxx_filtered = Sxx_dB[freq_mask, :]

# Convert Obspy time to Matplotlib date format
t_spec_num = mdates.date2num([start + t for t in t_spec])
t_spec_num[0] = mdates.date2num(start.datetime)
t_spec_num[-1] = mdates.date2num(end.datetime)

data_start_num = mdates.date2num(start.datetime)
data_end_num = mdates.date2num(end.datetime)

# ====================================================
# 5. Plot waveform and spectrogram (two subplots)
# ====================================================
# Create figure with two vertically stacked axes
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(FIG_W, FIG_H), sharex=True,
                               gridspec_kw={'height_ratios': [1, 1.4], 'hspace': 0.15})

# --- Upper panel: Seismic waveform ---
ax1.plot(tr.times("matplotlib"), tr.data, color='#1A1A1A', linewidth=0.5, alpha=0.95)
ax1.set_ylabel("Amplitude (cm s$^{-1}$)", fontsize=7)
ax1.set_ylim(AMP_RANGE)
ax1.set_yticks([-10, -5, 0, 5, 10])

# Add station and processing information
meta_text = f"{station}.{channel}.{network} [BP 1.00–30.00 Hz, dist=5.1km, azi=284°]"
ax1.text(0.02, 0.96, meta_text, transform=ax1.transAxes, fontsize=7.0, va='top', ha='left')

# --- Lower panel: Time-frequency spectrogram ---
im = ax2.pcolormesh(t_spec_num, f_filtered, Sxx_filtered, cmap='magma',
                    vmin=-80, vmax=20, shading='gouraud')
ax2.set_ylabel("Frequency (Hz)", fontsize=8)
ax2.set_ylim(1.5, 20.0)
ax2.set_yticks([2, 5, 10, 15, 20])

# --- Axis tick and label settings ---
ax2.set_xlim(data_start_num, data_end_num)
ax2.xaxis.set_major_locator(mdates.MinuteLocator(interval=2))
ax2.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))

# Unified style for all axes
for ax in [ax1, ax2]:
    ax.tick_params(which='major', length=3.5, labelsize=8)
    ax.tick_params(which='minor', length=0)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

ax2.set_xlabel("UTC time (hour)", fontsize=8, labelpad=2)

# --- Colorbar for spectrogram (embedded horizontal bar) ---
cb_ax = fig.add_axes([0.72, 0.76, 0.20, 0.022])
cbar = fig.colorbar(im, cax=cb_ax, orientation='horizontal')
cbar.set_ticks([-80, -40, 0, 20])

cbar.ax.tick_params(labelsize=6.0, pad=1.5, color='black', labelcolor='black', length=2, width=0.75)
cbar.set_label('Power (dB/Hz)', fontsize=8, labelpad=2, color='black')
cbar.outline.set_linewidth(0.75)

# Fine layout adjustment
plt.subplots_adjust(left=0.16, right=0.95, bottom=0.13, top=0.96)

# ====================================================
# 6. Export high-resolution vector PDF for journal submission
# ====================================================
output_pdf_path = "Nature_Single_Column_Seismic_Plot_Original_Pos.pdf"
plt.savefig(output_pdf_path, format='pdf', dpi=600, bbox_inches='tight')

print(f"PDF exported successfully: {os.path.abspath(output_pdf_path)}")
plt.show()
