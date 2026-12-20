load ADAR2_entropia.pdb, adar2
hide everything
show cartoon, adar2
bg_color white
set cartoon_transparency, 0

# Kolor według entropii: niebieski = zachowane, czerwony = zmienne, szary = brak danych
spectrum b, blue_white_red, adar2 and b > -0.5, minimum=0, maximum=2.5
color grey80, adar2 and b < -0.5

# Pozycje specyficzne dla Coleoidea (kryterium łagodne)
select coleo_spec, adar2 and resi 50+98+99+112+146+176+266+330+407+643
show sticks, coleo_spec and not name N+C+O
color orange, coleo_spec and elem C
set label_size, 20
label coleo_spec and name CA, "%s%s" % (resn, resi)

# Najmocniejsze kandydaty wyróżnione
select silne, adar2 and resi 643+112+146
show spheres, silne and name CA
set sphere_scale, 0.6

# Motyw HAE w centrum aktywnym (do pomiaru odległości)
select centrum, adar2 and pepseq HAE
show sticks, centrum and not name N+C+O
color magenta, centrum and elem C

orient adar2
set ray_opaque_background, 1