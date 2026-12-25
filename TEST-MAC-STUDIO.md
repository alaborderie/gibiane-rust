# Tester Gibiane Rust et Blood avec Cast3M sur Mac Studio M2 Ultra

## Pour démarrer

1. Crée un dossier vide **Essai-Gibiane** sur ton Mac. Garde tes études et l’installation de Cast3M en dehors de ce dossier.
2. Ouvre [Claude Desktop, onglet Code](https://code.claude.com/docs/en/desktop-quickstart), choisis une session **locale** et sélectionne ce dossier. Si tu n’as que le chat, demande à Claude les commandes une par une et exécute-les toi-même dans Terminal.
3. Copie dans Claude tout le texte à partir de « Mission », ou ouvre ce fichier dans le dossier et demande-lui de suivre sa section Mission. Relis les autorisations demandées. Tu peux commencer sans ton calcul personnel.
4. À la fin, relis **RAPPORT-TESTS-GIBIANE.md** et joins-le à ta réponse au mail d’Antoine. Un rapport partiel avec le premier message d’erreur est déjà utile.

## Mission

Aide-moi en français à tester sur ce Mac les deux interpréteurs expérimentaux de Gibiane face à l’exécutable officiel Cast3M. Agis dans le dossier d’essai local. Commence un fichier **RAPPORT-TESTS-GIBIANE.md** à sa racine dès maintenant, mets-le à jour après chaque étape, même si un outil manque. Préserve les essais antérieurs et utilise un nouveau dossier daté si nécessaire. Explique simplement chaque problème. Ne répare pas les moteurs pendant les essais.

### 1. Identifier le Mac et le véritable Cast3M

- Relève `sw_vers -productVersion`, `uname -m`, `xcode-select -p`, `xcodebuild -version`, `clang --version`, `git --version`, `python3 --version` et `command -v castem26`. Utilise un terminal natif arm64. Il faut Python 3.9 ou plus récent. Si une dépendance manque, explique ce qu’il faut installer et demande mon accord. Aucun sudo, aucune désactivation des protections du Mac.
- Si le lanceur manque dans le PATH, demande-moi où est Cast3M. Pour la distribution 2026 Mac arm64 examinée, le binaire indique macOS 26.0 minimum et le fichier Lisez-moi demande Xcode. Si nécessaire, laisse-moi utiliser mon installateur officiel autorisé, depuis son dossier via `./INSTALL_CAST3M.sh` ou `./INSTALL_CAST3M.sh -console`. Laisse-moi lire et accepter moi-même les conditions. Ne télécharge et ne publie aucune distribution du CEA. Ne lis pas les sources de Cast3M.
- Vérifie le chemin du lanceur autorisé, son aide `castem26 --aide` et la syntaxe d’un lancement en lot. Note la version réellement affichée au démarrage d’un calcul. Un nom de fichier ou un code de sortie nul ne prouve rien à lui seul. Si Cast3M est indisponible, poursuis les deux essais analytiques et marque toute comparaison Cast3M « non réalisée ».

### 2. Compiler les deux moteurs séparément

Depuis le dossier vide, lance ces commandes une à une. N’écrase jamais un dossier existant. Lis `AGENTS.md`, `CLAUDE.md` et la compétence `.cursor/skills/verify-gibiane-…/SKILL.md` de chaque dépôt. Note les deux révisions avec `git -C gibiane-rust rev-parse HEAD` et `git -C gibiane-blood rev-parse HEAD`.

```sh
git clone --depth 1 https://github.com/alaborderie/gibiane-rust.git
git clone --depth 1 https://github.com/alaborderie/gibiane-blood.git
```

Rust requiert [rustup](https://rustup.rs/) et Rust 1.99.1. Si rustup est présent, le fichier rust-toolchain.toml sélectionne la version. Vérifie `rustc --version` depuis le dépôt. Préviens-moi avant le téléchargement éventuel des outils.

```sh
(cd gibiane-rust && cargo build --release --locked -p gibiane-cli -j 2 && target/release/gibiane --version)
```

Pour Blood, vérifie le script Mac avec moi. Il télécharge [Blood 0.0.22 arm64](https://github.com/anomalyco/blood/releases/tag/v0.0.22), vérifie son SHA-256 et compile dans le dossier du dépôt. Les installateurs Linux ne conviennent pas ici.

```sh
(cd gibiane-blood && ./scripts/build-mac.sh && build/gibiane-blood --version)
```

Si un moteur échoue, consigne la commande, la première erreur et les versions, puis continue avec l’autre.

### 3. Comparer les trois calculs publics

Vérifie que `diff -qr gibiane-rust/corpus/v1 gibiane-blood/corpus/v1` ne signale aucune différence. Ne modifie ni les entrées ni les tolérances. Lance d’abord les contrôles analytiques indépendants.

```sh
(cd gibiane-rust && python3 scripts/verify.py)
(cd gibiane-blood && python3 scripts/verify.py)
```

Si l’aide du lanceur autorisé confirme qu’il accepte un fichier .dgibi en argument, exécute ensuite ce bloc. Si le PATH est incomplet, affecte à CASTEM le chemin absolu que j’ai confirmé.

```sh
CASTEM="$(command -v castem26)"
if test -n "$CASTEM" && test -x "$CASTEM"; then
  (cd gibiane-rust && python3 scripts/verify.py --castem "$CASTEM")
  (cd gibiane-blood && python3 scripts/verify.py --castem "$CASTEM")
fi
```

Chaque lancement imprime un dossier distinct sous `runs/`. Lis `mesures.md`, `report.json` et, pour les cas publics, les sorties et erreurs par moteur. Vérifie la bannière du véritable Cast3M et ses diagnostics. Contrôle les résultats des deux exécutions de référence entre eux. Si le lanceur demande une autre syntaxe ou écrit ailleurs, exécute chaque fichier inchangé dans son propre dossier avec la syntaxe de l’aide, garde les sorties et documente la différence. Limite ces petits essais à 120 s chacun. Aucun substitut à Cast3M.

- Barre en traction, 4 valeurs, dont déplacement axial proche de 9,52381 µm et réaction de −10 000 N.
- Poutre encastrée, 4 valeurs, dont flèche proche de 1,58730 mm et moment en valeur absolue de 2 000 N·m.
- Conduction, 6 valeurs, dont température médiane de 350 K et flux signé de −1 000 W/m².

Attends 14 mesures finies par moteur, un seul GBM_END par cas, sans erreur ni valeur manquante. Les valeurs arrondies ci-dessus servent de repères. Les références et seuils exacts sont dans `corpus/v1/manifest.json`. Pour chaque grandeur, utilise |x − r| ≤ atol + rtol × max(|x|, |r|). Donne aussi |x − r| / |r| si r est non nul. Si un résultat manque, indique « non comparable » avec la cause. Signale les avertissements ou sorties inattendues. Distingue toujours la théorie, l’exécution et la comparaison numérique avec Cast3M.

### 4. Me proposer mon propre calcul complexe

Demande-moi si je veux tester un cas supplémentaire, quelles données sont partageables avec Claude, quels fichiers annexes sont nécessaires et quelles grandeurs comptent (unités, point ou zone, pas de temps, convention de signe, tolérance physique). Si je décline, termine le rapport. Si le cas est confidentiel, ne lis ni modèle ni journaux dans Claude. Donne-moi les commandes locales et demande seulement des valeurs ou diagnostics anonymisés que j’autorise.

Travaille uniquement sur des copies d’un cas de confiance hors Git, dans trois dossiers de travail neufs. Vérifie avec moi les dépendances, écritures, commandes externes, chemins absolus, temps maximal et mémoire avant de lancer un gros calcul. Utilise la même entrée et les mêmes fichiers auxiliaires, vérifie leurs empreintes localement. Établis d’abord la référence avec Cast3M. Pour les deux autres, essaie `--parse-only` avant l’exécution. Utilise les chemins absolus des exécutables construits et lance depuis le dossier de chaque copie.

```sh
"$RUST" --parse-only etude.dgibi
"$RUST" etude.dgibi
"$BLOOD" --parse-only etude.dgibi
"$BLOOD" --data-dir donnees --out-dir sorties etude.dgibi
```

Définis RUST et BLOOD vers les exécutables locaux et remplace etude.dgibi par le nom réel. Pour Blood, prépare donnees et sorties si besoin, sinon omets les deux options. Conserve les messages et sorties sur le Mac. Si un opérateur manque, note le premier obstacle, le numéro de ligne et l’effet sur le calcul sans recopier de données privées. Propose, avec mon accord, un cas minimal original et anonyme pour reproduire le problème. Garde-le séparé de l’essai initial. Ne retire pas une étape de physique pour obtenir un succès.

### 5. Rédiger le rapport à renvoyer

Rédige **RAPPORT-TESTS-GIBIANE.md** en français, autonome et lisible dans un mail. Retire les chemins personnels, identifiants, fichiers propriétaires et extraits confidentiels. Remplis réellement toutes ces rubriques, sans inventer de mesure.

1. **Bilan en cinq lignes** — ce qui fonctionne, ce qui diverge, ce qui reste à tester et la correction prioritaire pour chaque moteur.
2. **Environnement et reproduction** — date, macOS, architecture, Xcode, compilateurs, versions des trois exécutables, commits, commandes reproductibles avec chemins relatifs et empreintes des seules entrées publiques.
3. **Exécutions** — un tableau par cas et par moteur avec compilation, analyse syntaxique si faite, exécution, code retour, durée, avertissements, fichiers produits et état final. Distingue « réussi », « écart », « bloqué », « non exécuté ». N’interprète pas un temps isolé comme un benchmark.
4. **Résultats chiffrés** — intègre les tableaux de `mesures.md` au rapport après contrôle. Donne les 14 grandeurs, unités, théorie, Cast3M, Rust et Blood, écarts absolus et relatifs contre Cast3M, seuils et verdicts pour chaque moteur. Compte les valeurs comparées, conformes, hors tolérance et manquantes sur 14 pour chacun. Ne compte jamais NOT_RUN comme une validation.
5. **Étude personnelle** — résume uniquement ce que je permets de communiquer, les grandeurs comparables et la première limite rencontrée. Si absente, écris « non testée ». Distingue original et variante.
6. **Anomalies à reproduire** — pour chacune, moteur, cas, instruction ou opérateur, ligne si connue, diagnostic anonymisé, attendu, obtenu, impact et piste à vérifier. Termine par les trois actions les plus utiles. Un accord sur ces cas ne valide pas tous les calculs.

Rouvre le fichier, contrôle les totaux et la confidentialité. Montre-moi où se trouve le rapport dans le Finder et propose un court texte de réponse à Antoine. Rappelle-moi de joindre **uniquement ce rapport relu** à ma réponse au mail. N’envoie rien automatiquement, ne pousse rien sur GitHub et ne joins ni l’étude ni l’archive Cast3M.
