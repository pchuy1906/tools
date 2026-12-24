import matplotlib.pyplot as plt
import numpy as np

# Load DATA.DAT (columns: Index, DFT_dE, ChIMES_dE, Phase)
indices = []
dft_de = []
chimes_de = []
phases = []

with open("DATA.DAT", "r") as f:
    for line in f:
        parts = line.strip().split()
        if not parts or parts[0].startswith("#"):
            continue
        indices.append(int(parts[0]))
        dft_de.append(float(parts[1]))
        chimes_de.append(float(parts[2]))
        phases.append(parts[3])

x = np.arange(len(phases))

fig, ax = plt.subplots(figsize=(8, 5), dpi=150)

# Plot DFT and ChIMES series
ax.plot(
    x, dft_de,
    marker="o", markersize=8, linewidth=2,
    color="#1f77b4", label="DFT"
)
ax.plot(
    x, chimes_de,
    marker="s", markersize=8, linewidth=2, linestyle="--",
    color="#d62728", label="ChIMES"
)

# Formatting axes and labels
ax.set_xticks(x)
ax.set_xticklabels(phases, fontsize=11, rotation=20, ha="right")
ax.set_ylabel(r"$\Delta E$ (meV/atom)", fontsize=12)
ax.set_xlabel("Bismuth Phase", fontsize=12)
ax.set_title("Bi Polymorph Relative Energies: DFT vs. ChIMES", fontsize=13)

ax.axhline(0, color="gray", linewidth=0.8, linestyle=":")
ax.grid(True, linestyle="--", alpha=0.4)
ax.legend(frameon=True, fontsize=11)

plt.tight_layout()
plt.savefig("delta_E_DFT_vs_ChIMES.png", dpi=300)
plt.show()

