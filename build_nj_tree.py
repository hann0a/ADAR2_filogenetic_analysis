
import os
import csv

from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor


# --------------------------------------------------
# 1. Ścieżki i ustawienia
# --------------------------------------------------

distance_file = "tree/tree_ufbs/adar2_full.mldist"
outgroup = "Homo_sapiens_ADARB1_P78563"

output_dir = "tree/tree_nj"
os.makedirs(output_dir, exist_ok=True)

unrooted_tree_file = os.path.join(
    output_dir, "adar2_nj_unrooted.treefile"
)

rooted_tree_file = os.path.join(
    output_dir, "adar2_nj.treefile"
)

matrix_file = os.path.join(
    output_dir, "adar2_distance_matrix.csv"
)


# --------------------------------------------------
# 2. Wczytanie macierzy odległości z IQ-TREE
# --------------------------------------------------

with open(distance_file, "r") as file:
    lines = [line.strip() for line in file if line.strip()]

n = int(lines[0])

if len(lines) != n + 1:
    raise ValueError(
        f"Nieprawidłowa liczba wierszy: oczekiwano {n}, "
        f"otrzymano {len(lines) - 1}."
    )

names = []
matrix = []

for line in lines[1:]:
    parts = line.split()

    name = parts[0]
    distances = [float(value) for value in parts[1:]]

    if len(distances) != n:
        raise ValueError(
            f"Nieprawidłowa liczba odległości dla {name}: "
            f"{len(distances)} zamiast {n}."
        )

    names.append(name)
    matrix.append(distances)

if len(set(names)) != n:
    raise ValueError("Nazwy taksonów nie są unikalne.")

if outgroup not in names:
    raise ValueError(f"Nie znaleziono outgroup: {outgroup}")


# --------------------------------------------------
# 3. Kontrola macierzy
# --------------------------------------------------

print("\nLICZBA TAKSONÓW:", n)

print("\nKontrola macierzy:")

for i in range(n):
    if abs(matrix[i][i]) > 1e-8:
        raise ValueError(
            f"Niezerowa wartość na przekątnej dla {names[i]}."
        )

    for j in range(n):
        if matrix[i][j] < 0:
            raise ValueError(
                f"Ujemna odległość: {names[i]} – {names[j]}"
            )

        if abs(matrix[i][j] - matrix[j][i]) > 1e-6:
            raise ValueError(
                f"Macierz nie jest symetryczna: "
                f"{names[i]} – {names[j]}"
            )

print("Macierz jest symetryczna.")
print("Wartości na przekątnej wynoszą zero.")
print("Nie wykryto ujemnych odległości.")


# Zapis pełnej macierzy do CSV
with open(matrix_file, "w", newline="") as file:
    writer = csv.writer(file)
    writer.writerow(["Taxon"] + names)

    for name, distances in zip(names, matrix):
        writer.writerow([name] + distances)

print(f"\nZapisano macierz: {matrix_file}")


# --------------------------------------------------
# 4. Przygotowanie macierzy dla Biopython
# --------------------------------------------------

# Biopython wymaga macierzy w postaci dolnego trójkąta.
# Oryginalny plik IQ-TREE zawiera pełną macierz,
# dlatego pobieramy wartości od początku wiersza
# do przekątnej włącznie.

lower_triangle = [
    matrix[i][:i + 1]
    for i in range(n)
]

distance_matrix = DistanceMatrix(
    names=names,
    matrix=lower_triangle
)


# --------------------------------------------------
# 5. Konstrukcja drzewa Neighbor-Joining
# --------------------------------------------------

constructor = DistanceTreeConstructor()

nj_tree = constructor.nj(distance_matrix)

print("\nUtworzono drzewo NJ.")


# --------------------------------------------------
# 6. Kontrola ujemnych długości gałęzi
# --------------------------------------------------

print("\nUjemne długości gałęzi przed ukorzenieniem:")

negative_branches = []

for clade in nj_tree.find_clades():
    if (
        clade.branch_length is not None
        and clade.branch_length < 0
    ):
        negative_branches.append(
            (clade.name, clade.branch_length)
        )

if negative_branches:
    for name, length in negative_branches:
        print(name, length)
else:
    print("Nie wykryto ujemnych długości gałęzi.")


# --------------------------------------------------
# 7. Zapis drzewa nieukorzenionego
# --------------------------------------------------

Phylo.write(
    nj_tree,
    unrooted_tree_file,
    "newick"
)

print(f"\nZapisano drzewo nieukorzenione: {unrooted_tree_file}")


# --------------------------------------------------
# 8. Ukorzenienie względem Homo sapiens
# --------------------------------------------------

# Zapamiętujemy długość gałęzi outgroup przed ukorzenieniem.
outgroup_clade = nj_tree.find_any(name=outgroup)

if outgroup_clade is None:
    raise ValueError("Nie znaleziono outgroup w drzewie NJ.")

outgroup_length = outgroup_clade.branch_length

nj_tree.root_with_outgroup(
    outgroup_clade,
    outgroup_branch_length=outgroup_length
)

Phylo.write(
    nj_tree,
    rooted_tree_file,
    "newick"
)

print(f"Zapisano drzewo ukorzenione: {rooted_tree_file}")


# --------------------------------------------------
# 9. Sprawdzenie wybranych kladów
# --------------------------------------------------

def contains_exact_clade(tree, taxa):
    """
    Sprawdza, czy wskazane taksony tworzą dokładny klad.
    """
    ancestor = tree.common_ancestor(taxa)

    descendants = {
        terminal.name
        for terminal in ancestor.get_terminals()
    }

    return descendants == set(taxa)


groups = {
    "Octopuses": [
        "Octopus_bimaculoides_XP_089209378.1",
        "Octopus_sinensis_XP_029637250.1"
    ],

    "Decapodiformes": [
        "Doryteuthis_opalescens_ACO52474.1",
        "Acanthosepion_pharaonis_CAE1178141.1"
    ],

    "Coleoidea": [
        "Octopus_bimaculoides_XP_089209378.1",
        "Octopus_sinensis_XP_029637250.1",
        "Doryteuthis_opalescens_ACO52474.1",
        "Acanthosepion_pharaonis_CAE1178141.1"
    ],

    "Cephalopoda": [
    	"Octopus_bimaculoides_XP_089209378.1",
    	"Octopus_sinensis_XP_029637250.1",
    	"Doryteuthis_opalescens_ACO52474.1",
    	"Acanthosepion_pharaonis_CAE1178141.1",
    	"Nautilus_pompilius_JACATO010000128"
]
}

print("\nOBECNOŚĆ WYBRANYCH KLADÓW W DRZEWIE NJ:")

for group_name, taxa in groups.items():
    result = contains_exact_clade(nj_tree, taxa)
    print(f"{group_name}: {result}")


# --------------------------------------------------
# 10. Wyświetlenie drzewa
# --------------------------------------------------

print("\nDrzewo NJ:")

Phylo.draw_ascii(nj_tree)



# --------------------------------------------------
# 11. Porównanie topologii NJ i ML – Robinson-Foulds
# --------------------------------------------------

import dendropy
from dendropy.calculate import treecompare

ml_tree_file = "tree/tree_ufbs/adar2_clean.tre"

taxon_namespace = dendropy.TaxonNamespace()

tree_settings = {
    "schema": "newick",
    "rooting": "force-unrooted",
    "taxon_namespace": taxon_namespace,
    "preserve_underscores": True
}

ml_tree = dendropy.Tree.get(
    path=ml_tree_file,
    **tree_settings
)

nj_tree_dendropy = dendropy.Tree.get(
    path=rooted_tree_file,
    **tree_settings
)

rf = treecompare.symmetric_difference(
    ml_tree,
    nj_tree_dendropy
)

number_of_taxa = len(taxon_namespace)
max_rf = 2 * (number_of_taxa - 3)

normalized_rf = rf / max_rf if max_rf > 0 else 0

print("\nPORÓWNANIE DRZEW ML I NJ:")

print("Liczba taksonów:", number_of_taxa)
print("Odległość Robinsona-Fouldsa:", rf)
print("Maksymalna odległość RF:", max_rf)
print("Znormalizowana odległość RF:", round(normalized_rf, 3))
print("Wspólne podziały:", (max_rf - rf) // 2)
