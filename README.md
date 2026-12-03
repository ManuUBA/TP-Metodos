# 📊 TP – Métodos Numéricos y Análisis de Redes

Trabajo práctico de **Métodos – Universidad de Buenos Aires (UBA)**.

## 📌 Descripción

Este proyecto aborda la aplicación de herramientas de álgebra lineal computacional y métodos numéricos al análisis de redes, utilizando como caso de estudio la distribución y conectividad de los museos de la Ciudad Autónoma de Buenos Aires.

A partir de datos geográficos, se construyen redes de museos y se implementan algoritmos numéricos para estudiar su estructura, analizar su importancia relativa y visualizar sus relaciones.

## 🧩 Contenido

El repositorio incluye dos notebooks de trabajo y un módulo de funciones auxiliares.

### Análisis de redes y museos

- Construcción de matrices de adyacencia a partir de distancias geográficas.
- Modelado de redes mediante grafos.
- Análisis de conectividad entre museos.
- Construcción de matrices de transición.
- Aplicación del algoritmo PageRank para identificar museos relevantes.
- Visualización geográfica de las redes.

### Métodos numéricos y álgebra lineal

- Factorización LU.
- Resolución de sistemas de ecuaciones lineales.
- Cálculo de matrices inversas.
- Normas matriciales y vectoriales.
- Número de condición de matrices.
- Análisis de matrices de transición y potencias matriciales.

## 📁 Estructura del repositorio

```text
TP-Metodos/
│
├── TP1.ipynb       # Primer trabajo práctico
├── TP2.ipynb       # Segundo trabajo práctico
├── funciones.py    # Funciones auxiliares y algoritmos
└── README.md
```

## 🛠️ Tecnologías y bibliotecas

El proyecto está desarrollado en Python y utiliza las siguientes herramientas:

| Biblioteca | Aplicación |
|---|---|
| NumPy | Operaciones matriciales y cálculo numérico |
| SciPy | Resolución de sistemas lineales |
| Pandas | Manipulación de datos |
| GeoPandas | Procesamiento de información geográfica |
| NetworkX | Construcción y análisis de grafos |
| Matplotlib | Visualización de resultados |
| Seaborn | Visualización estadística |

## 🚀 Ejecución

### 1. Clonar el repositorio

```bash
git clone https://github.com/ManuUBA/TP-Metodos.git
cd TP-Metodos
```

### 2. Instalar dependencias

```bash
pip install numpy scipy pandas geopandas networkx matplotlib seaborn jupyter
```

### 3. Ejecutar los notebooks

Iniciar Jupyter:

```bash
jupyter notebook
```

Abrir `TP1.ipynb` o `TP2.ipynb` y ejecutar las celdas correspondientes.

**Nota:** El proyecto utiliza conjuntos de datos geográficos externos, por lo que es necesario contar con conexión a Internet para obtenerlos.

## 🎓 Contexto académico

- **Universidad:** Universidad de Buenos Aires (UBA).
- **Facultad:** Facultad de Ciencias Exactas y Naturales.
- **Carrera:** Licenciatura en Ciencia de Datos.
- **Lenguaje:** Python.
- **Enfoque:** Métodos numéricos, álgebra lineal computacional y análisis de redes.

---

*Trabajo práctico realizado con fines académicos.*
