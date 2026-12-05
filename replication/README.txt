REPLICATION PHOTON X — paquet autonome, 2026-12-05

Depuis ce dossier, avec Python 3 et NumPy disponibles :

    python reproduce.py

Execution observee : Python3.12.14, NumPy2.3.5, Windows11 ; six resolutions
en54.2s sur cet environnement. Pas d'installation automatique. Maximum six
resolutions, iterations bornees; garde600s verifiee entre resolutions seulement,
pas un timeout dur pendant une resolution. Les performances peuvent varier.

Le script charge exclusivement les fichiers relatifs sources/optics_core.py,
sources/coupler_r2.py et sources/reference_results.json. Aucune archive externe
ni connexion reseau n'est necessaire. Relancer remplace results.json,
progress.json et les deux modes_dx*.npz. Pour conserver la livraison immuable,
travailler dans une copie du dossier. Le rapport livre decrit l'execution
observee; il n'est pas regenere par cette commande.

Fichiers :
PROTOCOLE.txt : protocole ecrit avant le calcul.
reproduce.py : nouvelle orchestration et controles numeriques.
sources/optics_core.py, coupler_r2.py : solveur R2b, copies exactes.
sources/controle_evanescent.py, controle_compatibilite.py : anciens scripts
conserves pour audit seulement; ne pas les lancer comme points d'entree de
ce paquet (leurs anciens chemins relatifs visent l'organisation historique).
sources/reference_results.json : extrait numerique des references archivees,
avec SHA256 de leurs originaux, sans chemins locaux personnels.
results.json : toutes resolutions, controles, versions et ecarts aux archives.
progress.json : journal numerique des six resolutions, aucun log de chat.
modes_dx0.5.npz, modes_dx0.375.npz : modes complexes et coordonnees x en um;
tableau modes[mode,y,x], ordre pair puis impair.
RAPPORT_REPLICATION.txt : resultat autonome et limites.
source_integrity.json : comparaison SHA256 des quatre sources Python avec
leurs originaux lus apres execution; chemins relatifs au dossier de recherche.
MANIFEST_SHA256.json : tailles et SHA256 des fichiers livres, hors manifeste
lui-meme. Ces hashes sont des controles d'integrite, pas une certification
scientifique, une preuve de nouveaute ni une date de publication.

L'execution utilise le solveur archive. L'independance porte sur l'agent de
verification, la lecture critique et certains controles recalcules, pas sur
une seconde implementation des modes ni sur une nouvelle methode numerique.
Les modifications apres calcul ont seulement retire les chemins absolus des
metadonnees et adapte la lecture des valeurs de reference a cet extrait.
Les hashes du script execute et du script portable sont distingues dans JSON.

Aucune licence nouvelle, affiliation ou co-auteur n'est impose par ce paquet.
La decision de licence et la diffusion publique appartiennent au depot parent.
