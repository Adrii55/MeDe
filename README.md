# 🧬 Bioinformática Computacional — Métodos Numéricos

Proyecto académico para la materia **Métodos Numéricos** (Abril 2026).  
Modelado y resolución de sistemas lineales complejos aplicados a **Bioinformática Computacional**.

---

## 📋 Descripción del Problema

Se modela el balance estacionario de tres fuerzas evolutivas en una población genómica usando el modelo de Wright-Fisher linealizado, produciendo el sistema **Ax = b**:

| Variable | Fuerza evolutiva | Significado |
|----------|-----------------|-------------|
| **x₁** | Frecuencia alélica (A) | Proporción del alelo A en la población |
| **x₂** | Tasa de mutación (μ) | SNPs detectados por GATK por generación |
| **x₃** | Presión de selección (s) | Ventaja del alelo resistente |

---

## 🔬 Tres Escenarios Reales

| Escenario | Caso real | κ(A) |
|-----------|-----------|------|
| **🧬 Equilibrio HWE** | Control de calidad — Proyecto 1000 Genomas | ≈ 7.8 |
| **🦠 Resistencia AMR** | *K. pneumoniae* resistente a carbapenémicos | ≈ 285 |
| **⚠ Parálogos BRCA1/P1** | Regiones con 99.85% identidad → MAPQ=0 en BWA-MEM | ≈ 1.1×10⁶ |

---

## ⚙️ Métodos Implementados

| Método | Tipo | Complejidad | Uso real |
|--------|------|-------------|----------|
| **Factorización LU** | Directo | O(n³/3) | GATK, NumPy/SciPy, LAPACK |
| **Jacobi** | Iterativo | O(n²/iter) | Paralelización HPC |
| **Gauss-Seidel** | Iterativo | O(n²/iter) | Pipelines secuenciales |
| **SOR** | Iterativo | O(n²/iter) | Dispositivos portátiles (Nanopore) |
| **Grad. Conj. Precondicionado** | Krylov | O(n²/iter) | PLINK2, Salmon, BEAST2 |

---

## 🗂️ Estructura del Proyecto

```
📁 bioinfo-metodos-numericos/
├── index.html   ← Estructura HTML con las 5 pestañas
├── style.css    ← Estilos (paleta de nucleótidos A/T/G/C)
├── main.js      ← Toda la lógica: solvers, gráficos, Three.js
└── README.md    ← Este archivo
```

---

## 🚀 Cómo Usar

### Opción 1 — Abrir directamente
```bash
# Clona el repositorio
git clone https://github.com/TU_USUARIO/bioinfo-metodos-numericos.git

# Abre index.html en tu navegador
open index.html        # macOS
start index.html       # Windows
xdg-open index.html    # Linux
```

### Opción 2 — GitHub Pages
1. Ve a **Settings → Pages** en tu repositorio
2. En *Source* selecciona la rama `main` y la carpeta raíz `/`
3. Guarda — en unos minutos estará disponible en:  
   `https://TU_USUARIO.github.io/bioinfo-metodos-numericos`

> ⚠️ No se requiere servidor — todo corre en el navegador sin backend.

---

## 🖥️ Funcionalidades de la Página Interactiva

### ⚙ Solver Genómico
- Editor de matriz A (3×3) y vector b completamente editable
- Carga rápida de los 3 escenarios con un clic
- Selección de método, tolerancia, máx. iteraciones y punto inicial
- Análisis automático de κ(A), det(A) y radio espectral ρ
- Consola de resultados con residual ‖Ax−b‖∞

### 📈 Convergencia
- Gráficos log-escala de error vs iteración para los 4 escenarios
- Comparación de SOR con distintos valores de ω (0.8, 1.0, 1.2, 1.5, 1.85)

### 🧬 Geometría 3D
- Visualización Three.js de los tres planos en ℝ³
- Rotación con mouse drag · Zoom con scroll
- Punto de intersección (solución) marcado en blanco
- Selector de escenario en tiempo real

### 📊 Tabla Comparativa
- Tabla generada dinámicamente con los 5 métodos × 3 escenarios
- Gráfico de barras de iteraciones por escenario

### 📘 Pseudocódigos
- Pseudocódigo comentado de los 5 algoritmos con sintaxis coloreada
- Referencias a herramientas reales (GATK, PLINK2, Salmon, BEAST2)

---

## 📚 Librerías CDN Utilizadas

| Librería | Versión | Uso |
|----------|---------|-----|
| [Three.js](https://threejs.org/) | r128 | Visualización 3D de planos |
| [Chart.js](https://www.chartjs.org/) | 3.9.1 | Gráficos de convergencia |
| [JetBrains Mono](https://fonts.google.com/specimen/JetBrains+Mono) | — | Fuente monoespaciada |
| [Inter](https://fonts.google.com/specimen/Inter) | — | Fuente sans-serif |

> Las librerías se cargan desde CDN — requiere conexión a internet en la primera carga.

---

## 📖 Referencias

- Burden, R. & Faires, J. (2011). *Numerical Analysis* (9ª ed.). Brooks/Cole.
- Li, H. & Durbin, R. (2009). Fast and accurate short read alignment with BWA. *Bioinformatics*, 25(14).
- McKenna, A. et al. (2010). The Genome Analysis Toolkit (GATK). *Genome Research*, 20(9).
- Saad, Y. (2003). *Iterative Methods for Sparse Linear Systems* (2ª ed.). SIAM.
- Crow, J. F. & Kimura, M. (1970). *Population Genetics Theory*. Harper & Row.

---

## 🎓 Información Académica

| Campo | Detalle |
|-------|---------|
| Materia | Métodos Numéricos |
| Carrera | Ingeniería en Sistemas |
| Fecha | Abril 2026 |
| Tolerancia | 10⁻⁶ |
