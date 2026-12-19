# ============================================================================
# ADAR2: przodek Coleoidea vs przodek Cephalopoda (modele z AlphaFold Server)
# Uruchom w folderze z modelami:  pymol ancestral_pymol.pml
# albo w PyMOL: File > Run Script...
# !!! Zmień nazwy plików w dwóch pierwszych liniach "load" na swoje.
# Numer reszty w modelu = numer kolumny alignmentu (alignment_column z tabeli).
# ============================================================================

reinitialize
bg_color white
set cartoon_fancy_helices, 1
set ray_opaque_background, on

load ancestor_Coleoidea_structure.cif, cole
load ancestor_Cephalopoda_structure.cif, ceph

# ----------------------------------------------------------------------------
# 1) Nałożenie i RMSD (tylko atomy C-alfa)
#    cycles=0: RMSD ze WSZYSTKICH par atomów, bez odrzucania odstających
#    (domyślne 5 cykli obcina odstające i zaniża RMSD, a chcemy uczciwą liczbę)
# ----------------------------------------------------------------------------
print "=== RMSD, wszystkie C-alfa (cycles=0) ==="
align cole and name CA, ceph and name CA, cycles=0
print "=== RMSD po odrzuceniu odstających (domyślnie) ==="
align cole and name CA, ceph and name CA
# Liczby czytasz z konsoli PyMOL: "RMSD = X Å (N to N atoms)". Zapisz obie.

# ----------------------------------------------------------------------------
# 2) Scena 1: pewność predykcji pLDDT (AlphaFold zapisuje ją w kolumnie B)
#    niebieski > 90, cyjan 70-90, żółty 50-70, pomarańczowy < 50
# ----------------------------------------------------------------------------
hide everything
show cartoon, cole
color blue,   cole
color cyan,   cole and b < 90
color yellow, cole and b < 70
color orange, cole and b < 50
orient
scene plddt, store

# ----------------------------------------------------------------------------
# 3) Scena 2: 15 podstawień na pniu Coleoidea
#    zielone = zachowawcze, czerwone = zmiana ładunku, pomarańczowe = pozostałe
# ----------------------------------------------------------------------------
select kons,    cole and resi 41+328+521+539+588
select ladunek, cole and resi 55+61+89+218+524
select inne,    cole and resi 42+129+189+262+286
select wszystkie, kons or ladunek or inne

hide everything
show cartoon, cole
color grey80, cole
show sticks, wszystkie
color forest,    kons    and elem C
color firebrick, ladunek and elem C
color orange,    inne    and elem C
util.cnc wszystkie
show spheres, wszystkie and name CA
set sphere_scale, 0.35, wszystkie
label wszystkie and name CA, "%s%s" % (resn, resi)
set label_size, 16
set label_color, black
orient
scene podstawienia, store

# ----------------------------------------------------------------------------
# 4) Pewność predykcji w miejscach podstawień (pLDDT, wartość w kolumnie B)
#    niskie pLDDT (< 70) = pozycja w modelu mało wiarygodna
# ----------------------------------------------------------------------------
print "=== pLDDT w 15 miejscach: numer, aminokwas, pLDDT ==="
iterate (wszystkie and name CA), print(resi, resn, round(b, 1))

# ----------------------------------------------------------------------------
# 5) Scena 3 (opcjonalnie): przodek głowonogów obok, ta sama reszta
#    odkomentuj, żeby zobaczyć "z czego na co" w tym samym miejscu
# ----------------------------------------------------------------------------
# select ceph_wszystkie, ceph and resi 41+42+55+61+89+129+189+218+262+286+328+521+524+539+588
# show cartoon, ceph
# color grey90, ceph
# set cartoon_transparency, 0.6, ceph
# show sticks, ceph_wszystkie
# color cyan, ceph_wszystkie and elem C
# label ceph_wszystkie and name CA, "%s%s" % (resn, resi)
# scene porownanie, store

# ----------------------------------------------------------------------------
# 6) Zapis rysunku (zdejmij # przed uruchomieniem; ray trwa chwilę)
# ----------------------------------------------------------------------------
# scene podstawienia, recall
# png rycina_podstawienia.png, width=2400, height=1800, dpi=300, ray=1
# scene plddt, recall
# png rycina_plddt.png, width=2400, height=1800, dpi=300, ray=1
