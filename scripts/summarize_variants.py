# ============================================
# Auteur : Alem Mohamed
# Description : Parse et visualise les variants
# SARS-CoV-2 détectés par Snippy
# ============================================

import pandas as pd
import matplotlib.pyplot as plt
import sys
import os

tab_file = "results/SRR15607266/SRR15607266.tab"
output_csv = "results/SRR15607266/variants_summary.csv"
output_plot = "results/SRR15607266/variant_map.png"


print("Lecture du fichier variants...")
df = pd.read_csv(tab_file, sep="\t")


print(f"Colonnes disponibles : {list(df.columns)}")
print(f"\nAperçu des données :")
print(df.head())


print("\n========== RÉSUMÉ ==========")
print(f"Total variants : {len(df)}")
print(f"SNPs : {len(df[df['TYPE'] == 'snp'])}")
print(f"Délétions : {len(df[df['TYPE'] == 'del'])}")
print(f"Insertions : {len(df[df['TYPE'] == 'ins'])}")
print(f"\nPosition min : {df['POS'].min()}")
print(f"Position max : {df['POS'].max()}")
print("=============================\n")

# --- BLOC 5 : Variants importants (Spike) ---
# La protéine Spike est entre les positions 21563 et 25384
print("Variants dans la protéine Spike :")
spike = df[(df['POS'] >= 21563) & (df['POS'] <= 25384)]
print(spike[['POS', 'TYPE', 'REF', 'ALT']])
print(f"\nTotal variants Spike : {len(spike)}\n")

# --- BLOC 6 : Sauvegarder en CSV ---
df.to_csv(output_csv, index=False)
print(f"CSV sauvegardé : {output_csv}")

# --- BLOC 7 : Graphique ---
print("Génération du graphique...")

# Séparer SNPs et délétions pour les colorier différemment
snps = df[df['TYPE'] == 'snp']
dels = df[df['TYPE'] == 'del']

# Créer la figure
fig, ax = plt.subplots(figsize=(14, 4))

# Dessiner les SNPs en bleu
ax.scatter(
    snps['POS'],           # position sur l'axe X
    [1] * len(snps),       # tous à hauteur 1 sur l'axe Y
    color='steelblue',
    alpha=0.7,
    s=100,
    label=f'SNPs ({len(snps)})',
    zorder=3
)

# Dessiner les délétions en rouge
ax.scatter(
    dels['POS'],
    [1] * len(dels),
    color='crimson',
    alpha=0.9,
    s=150,
    marker='v',            # triangle vers le bas pour les délétions
    label=f'Délétions ({len(dels)})',
    zorder=3
)

# Ligne horizontale représentant le génome
ax.axhline(y=1, color='gray', linewidth=0.8, zorder=1)

# Marquer la région Spike
ax.axvspan(21563, 25384, alpha=0.1, color='orange', label='Protéine Spike')

# Annoter le variant D614G (position 23403)
ax.annotate(
    'D614G\n(23403)',
    xy=(23403, 1),
    xytext=(23403, 1.3),
    fontsize=8,
    ha='center',
    color='darkred',
    arrowprops=dict(arrowstyle='->', color='darkred')
)

# Mise en forme
ax.set_xlabel("Position sur le génome (bases)", fontsize=11)
ax.set_title(
    "Carte des variants SARS-CoV-2 Delta vs Wuhan-Hu-1\n"
    "Échantillon : SRR15607266 | Outil : Snippy 4.0.2 | Auteur : Alem Mohamed",
    fontsize=12
)
ax.set_xlim(0, 30500)
ax.set_ylim(0.5, 1.8)
ax.set_yticks([])
ax.legend(loc='upper left', fontsize=9)
plt.tight_layout()

# Sauvegarder
plt.savefig(output_plot, dpi=150)
print(f"Graphique sauvegardé : {output_plot}")
print("\nTerminé !")
