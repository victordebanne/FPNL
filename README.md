# Fonctions de Propagation Non Linéaires pour résolution numérique des EDO

L’objectif de ce travail était d’explorer des technique de résolution numérique
d’équations différentielles de la forme $y′= f(y)$. 
En partant de la méthode d'Euler et en évitant les techniques de résolution numériques par Jacobienne, j'ai cherché à developper une famille de fonctions assurant de meilleures stabilités et sécurités pour de grands pas de temps fixés, sans garantire evidemment une meilleure précision. 

## Aperçu
FPNL est une note d'exploration méthématique et une petite bibliothèque de résolution numérique d'EDO. 

![frottement](docs/frottement2D.png)
![frottementtableau](docs/Frottement2DTableau.png)

ici, analytic est en réalité un RK4 à très petit pas. 

## Installation

```bash
git clone https://github.com/victordebanne/FPNL.git
cd FPNL
python3 -m venv .venv
source .venv/bin/activate
pip install -e .
```

## Utilisation

### vérification via les experiences 

### utilisation comme bibliothèque de résolution d'équations différentielles

```Python
from fpnl import fpnl, g_function, compute_lambda, compute_y_t_h

def my_edo(X):
    mu = 1
    y_1 = X[1]
    y_2 = mu*(1 - X[0]**2)*X[1] - X[0]
    return [y_1, y_2]

compute_y_t_h(my_edo, [5, 2], 0.2, "tanh")
```

### les fonctions de résolution

`compute_y_t_h` est l'abstraction principale. calcul $y(t + h)$ pour un $h$ donné et un $y(t)$ donné. 

`compute_lambda(f_y_t, y_t)` retourne la matrice $A=\frac{f(y)y^T}{||y||^2}$

`fpnl(x, function)` retourne un scalaire, calcul l'image de x par la fpnl choisie. "exp", "euler", "log", "tanh"
    
`g_function(h, A, function)` prend en argument le pas $h$ et $A=\frac{f(y)y^T}{||y||^2}$ ainsi que la fonction de propagation (appelle `fpnl()`) retoune $g(hA)$


### écrire une EDO 

```Python
def my_edo(X):       #une equation de E^n dans F^m, X sous forme de liste      
    mu = 1           #paramètres de l'edo
    y_1 = X[1]      
    y_2 = mu*(1 - X[0]**2)*X[1] - X[0]
    ...
    ...
    y_n = ...
    return [y_1, y_2, ..., y_n] #retourne une liste de m valeurs
```
    


## Fonctionnement 

L'algorithme utilise des fonctions de propagation, terme que j'ai emprunté aux réseaux de neurones. 

L'idée pricipale est de considérer deux définitions, celle de sûreté absolue et celle de sûreté relative. Certaines fonctions sont plus sûres que la méthode d'Euler pour approximer une fonction définie par une équation différentielle, et d'autres ne peuvent pas diverger dans un certain domaine de définition. 

La dérivation et le fonctionnement précis sont détaillés dans la note mathématique dans `docs/` [ici](docs/FPNL_note_mathematique.pdf)

En résumé, le développement limité de la solution à l'ordre 1 est la méthode d'Euler. Les autres termes ne sont pas exactes car ils ne sont que des extrapolations et pas le calcul des dérivées secondes, troisièmes... 

$$
\begin{aligned}
y(t+h) &= e^{h \lambda }y(t) \longrightarrow \text{vrai à l'odre 1}\\
y(t+h) &= g(h \lambda)y(t) \longrightarrow \text{vrai à l'odre 1}\\
\end{aligned}
$$

Les fonctions de propagations sont donc ces fonctions $g$ qui respectent ces trois critères : $g(0) = 1, g'(0) = 1$ et $g$ est bien définie au voisinage de $0$. Et les fonctions qui m'interessent, sont les fonctions croissantes, monotones, continues et dérivables au voisinage de $0$, inférieurs ou égales à Euler $(x + 1)$ sur $[0, +\infty[$ et supérieures ou égales à Euler sur $]-\infty, 0]$

## Défauts et projets à venir

- la recherche devrait s'étendre aux complexes
- intégrer une application concrète (ce travail a été mené pour une simulation de voile avec des problèmes de divergences dus à l'utilisation de la méthode d'Euler à grands pas)
- les méthodes adaptatives sont exploratoires et ne dérivent pas d'un comportement des équations différentielles. Ces méthodes sont parfois les plus précises, mais probablement par hasard. 