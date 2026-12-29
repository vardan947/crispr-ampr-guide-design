import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

KEEP, REJECT, REAL = "#2a7ab9", "#c8cdd2", "#d95f02"   # colour-blind safe-ish

# ---- read the comparison table ----
rows = list(csv.DictReader(open("my_vs_crispor_v2.csv")))
for r in rows:
    r["codon"] = int(r["codon"]); r["d16"] = float(r["Doench16"])
kept = [r for r in rows if r["my_decision"] == "keep"]
rej  = [r for r in rows if r["my_decision"] == "reject"]

# ---- Figure 1: where the guides cut, and how well they score ----
fig, ax = plt.subplots(figsize=(8, 4.5))
ax.scatter([r["codon"] for r in rej],  [r["d16"] for r in rej],  c=REJECT, s=40, label=f"Rejected ({len(rej)})")
ax.scatter([r["codon"] for r in kept], [r["d16"] for r in kept], c=KEEP,   s=40, label=f"Kept ({len(kept)})")
ax.axvline(287/2, color="black", ls="--", lw=1)
ax.text(287/2 + 3, 82, "half-way rule", fontsize=9, va="top")
ax.set_xlabel("Cut position (codon of 287)")
ax.set_ylabel("Doench '16 efficiency score")
ax.set_title("Guides in AmpR: position vs predicted efficiency")
ax.legend(frameon=False)
fig.tight_layout(); fig.savefig("fig1_position_vs_score.png", dpi=200); plt.close(fig)

# ---- Figure 2: the funnel ----
fig, ax = plt.subplots(figsize=(6, 4))
labels = ["All targets", "Cut inside AmpR", "Pass all filters"]
vals = [603, 98, 28]
bars = ax.bar(labels, vals, color=[REJECT, REJECT, KEEP])
for b, v in zip(bars, vals):
    ax.text(b.get_x() + b.get_width()/2, v + 8, str(v), ha="center")
ax.set_ylabel("Number of guides")
ax.set_title("From 603 targets to 28 guides")
fig.tight_layout(); fig.savefig("fig2_funnel.png", dpi=200); plt.close(fig)

# ---- Figure 3: seed length sweep ----
k   = [4, 5, 6, 8, 10, 12, 16, 20]
pct = [8.2, 49.0, 87.8, 99.0, 100, 100, 100, 100]
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(k, pct, marker="o", color=KEEP)
ax.axvline(12, color="black", ls="--", lw=1)
ax.text(12.3, 20, "Cas9 reads 12", fontsize=9)
ax.set_xlabel("Seed length (bases next to the PAM)")
ax.set_ylabel("Guides with a unique seed (%)")
ax.set_ylim(0, 105)
ax.set_title("Seed uniqueness on pBAD30")
fig.tight_layout(); fig.savefig("fig3_seed_sweep.png", dpi=200); plt.close(fig)

# ---- Figure 4: the shuffle control ----
fig, ax = plt.subplots(figsize=(5, 4))
ax.bar(["Real plasmid", "Shuffled\n(mean of 30)"], [603, 613], yerr=[0, 21.1],
       color=[KEEP, REAL], capsize=6)
ax.set_ylabel("Cas9 targets found")
ax.set_ylim(0, 700)
ax.set_title("Target count: real vs shuffled")
fig.tight_layout(); fig.savefig("fig4_shuffle_control.png", dpi=200); plt.close(fig)
print("saved 4 figures")