PHOTON X — NOTE TECHNIQUE 1.0.0 — 5 DECEMBRE 2026
François McCluskey
DOI: https://doi.org/10.5281/zenodo.24873943
Sources: https://github.com/humanearforai/photonx-optical-forces
Note indépendante; aucun remplacement des publications CHU antérieures.
Lire output/PhotonX_note_technique_1.0.0.pdf.

REPRODUIRE LE CALCUL
Dans une copie de replication/, Python3 avec NumPy : python reproduce.py
Le script utilise uniquement les sources relatives du paquet, six solves.
Il remplace ses sorties dans la copie ; préserver l'archive livrée.
Versions de l'exécution livrée : Python3.12.14, NumPy2.3.5, Windows11.
Le rapport distingue code exécuté et adaptations de chemins après calcul.
Autres preuves : collective/verifier_matrices.py, seulement algèbre des matrices,
sans simulation mobile. Les sources historiques d'audit ne sont pas les points
d'entrée du nouveau paquet ; suivre replication/README.txt.

REGENERER LA NOTE
python build_note.py, depuis la racine du paquet : Python3, NumPy, Pillow,
ReportLab ; données replication/results.json et modes_dx0.5.npz.
Polices Windows Segoe UI/Segoe UI Bold/Segoe UI Symbol attendues dans
C:/Windows/Fonts. Aucune police propriétaire n'est redistribuée. Adapter ces
trois chemins à des polices couvrant les glyphes mathématiques sur autre OS,
puis vérifier visuellement le rendu. Le PDF fourni est déjà incorporé et vérifié.
Poppler pdftoppm sert à la vérification visuelle, pas au calcul scientifique.

INTEGRITE
MANIFEST_SHA256.json : chemins relatifs, tailles et hashes de tous les fichiers
du paquet, sauf manifeste lui-même. python verifier_manifest.py vérifie les octets.
Le SHA de l'archive ZIP est placé dans SHA256_LIVRAISON.txt hors archive.
Aucun hash n'est une preuve de priorité, de nouveauté ni de validité physique.
L'archive ne contient ni identifiants d'authentification, ni données personnelles
de conversation, ni photos. Aucun mot de passe, jeton ou code de connexion requis.

PORTEE DE LA RELECTURE
Claude a lu la note v1 et les pièces textuelles et recoupé l'arithmétique, sans
exécuter le solveur. SUIVI_RELECTURE.txt précise la version et les corrections.
Réexécution par un autre agent avec même solveur : pas Maxwell indépendant.
Résultat : coefficients de force conditionnels et mélange INSTABLE à puissances
maintenues ; pas de stabilité libre, loi de gravité ou preuve expérimentale.

LICENCES
Note, figures et données originales: CC BY 4.0. Code original: MIT.
Voir LICENSES.txt et LICENSE-MIT.txt. Dépendances externes non redistribuées.
Les sources historiques conservent leurs octets, identifiés par leurs hashes.
La publication ne transforme pas un calcul scalaire en validation physique.
