# Funciones del grupo 3D
#Martin Cuestas 466/24
#Manuel Selen Oliveros 501/24
#Leonardo Dominguez 285/22
# Carga de paquetes necesarios para graficar
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd # Para leer archivos
import geopandas as gpd # Para hacer cosas geográficas
import seaborn as sns # Para hacer plots lindos
import networkx as nx # Construcción de la red en NetworkX
import scipy
from scipy.linalg import solve_triangular

museos = gpd.read_file('https://raw.githubusercontent.com/MuseosAbiertos/Leaflet-museums-OpenStreetMap/refs/heads/principal/data/export.geojson')
barrios = gpd.read_file('https://cdn.buenosaires.gob.ar/datosabiertos/datasets/ministerio-de-educacion/barrios/barrios.geojson')
G_layout = {i:v for i,v in enumerate(zip(museos.to_crs("EPSG:22184").get_coordinates()['x'],museos.to_crs("EPSG:22184").get_coordinates()['y']))}

def construye_adyacencia(D,m):
    # Función que construye la matriz de adyacencia del grafo de museos
    # D matriz de distancias, m cantidad de links por nodo
    # Retorna la matriz de adyacencia como un numpy.
    D = D.copy()
    l = [] # Lista para guardar las filas
    for fila in D: # Recorriendo las filas, anexamos vectores lógicos
      c = [] # Lista para guardar las columnas de una fila
      i = 0 # Contador de museos considerados para cada nodo para evitar que se agreguen más de m-museos
      for columna in fila: # Recorriendo la columna de la fila examinamos cada museo para dicha fila
        if (columna<=fila[np.argsort(fila)[m]] and i<m+1):
          c.append(True) # Si el nodo esta a una a una distancia menor o igual a la del m-esimo más cercano, lo agregamos a lista
          i=i+1 # Actualizamos el contador
        else:
          c.append(False) #Si el nodo no esta a una distancia menor o igual a la del m-esimo más cercano, no lo agregamos a lista
      l.append(c) #Agregamos la fila
    A = np.asarray(l).astype(int) # Convertimos a entero
    np.fill_diagonal(A,0) # Borramos diagonal para eliminar autolinks
    return(A)

def calcularLU(matriz):
    # Función que calcula el LU de una matriz
    # matriz: una matriz cuadrada (NxN)
    # Retorna la factorización LU a través de una lista con dos matrices L y U de NxN.
    L, U = [],[]
    matriz_copia = matriz.copy() #Copio matriz
    n=matriz.shape[0] #la matriz es cuadrada

    for k in range(n-1):
        # Tomamos los elementos de la columna del pivoteo y los dividimos por el elemento de la diagonal.
        # Ahora tenemos el factor multiplicativo de cada fila
        matriz_copia[k+1:, k] = matriz_copia[k+1:, k] / matriz_copia[k, k]

        # A cada fila debajo del pivoteo le restamos el producto externo del factor multiplicativo x la fila del pivoteo,
        # (excepto la columna del pivoteo para guardanos el factor multiplicativo)
        matriz_copia[k+1:, k+1:] -= np.outer(matriz_copia[k+1:, k], matriz_copia[k, k+1:])

    #Obtenemos L y U
    L = np.tril(matriz_copia,-1) + np.eye(matriz.shape[0]) #obtenemos tringular inferior con diagonal 0 y le sumamos una diagonal de 1
    U = np.triu(matriz_copia) #obtenemos diagonal superior incluyendo la diagonal
    return [L, U]

def calcula_matriz_C(A):
    # Función para calcular la matriz de trancisiones C
    # A: Matriz de adyacencia
    # Retorna la matriz C

    grados = np.sum(A, axis=1) #vemos el grado de cada fila
    K = np.diag(grados)  #La diagonal K con los grados de cada fila
    inversa_de_k = np.diag(1/grados) #La inversa de K (seria el inverso multiplicativo de cada uno)
    transpuesta_A = A.transpose()

    C = transpuesta_A@inversa_de_k # Calculamos C multiplicando la transpuesta de A y la inversa de K

    return C
    
def calcula_pagerank(A,alfa):
    # Función para calcular PageRank usando LU
    # A: Matriz de adyacencia
    # d: coeficientes de damping
    # Retorna: Un vector p con los coeficientes de page rank de cada museo
    C = calcula_matriz_C(A)
    N = np.shape(A)[0] # Obtenemos el número de museos N a partir de la estructura de la matriz A
    M = (N/alfa) * (np.eye(N) - (1-alfa) * C)
    L= calcularLU(M)[0] # Calculamos descomposición LU a partir de C y d
    U = calcularLU(M)[1]
    b = (N/alfa) * np.ones(N)  # Vector de 1s, multiplicado por el coeficiente correspondiente usando d y N.
    Up = scipy.linalg.solve_triangular(L,b,lower=True) # Primera inversión usando L
    p = scipy.linalg.solve_triangular(U,Up) # Segunda inversión usando U
    return p

def calcula_matriz_C_continua(D):
    # Función para calcular la matriz de trancisiones C
    # D: Matriz de distancia
    # Retorna la matriz C en versión continua
    D = D.copy()
    F = 1/D
    np.fill_diagonal(F,0)
    Kinv = np.diag(1/(np.sum(F, axis=1))) # Calcula inversa de la matriz K, que tiene en su diagonal la suma por filas de F
    C = Kinv @ F # Calcula C multiplicando Kinv y F
    return C

def calcula_B(C,cantidad_de_visitas):
    # Recibe la matriz T de transiciones, y calcula la matriz B que representa la relación entre el total de visitas y el número inicial de visitantes
    # suponiendo que cada visitante realizó cantidad_de_visitas pasos
    # C: Matirz de transiciones
    # cantidad_de_visitas: Cantidad de pasos en la red dado por los visitantes. Indicado como r en el enunciado
    # Retorna:Una matriz B que vincula la cantidad de visitas w con la cantidad de primeras visitas v
    B = np.zeros_like(C)
    for i in range(cantidad_de_visitas):
      B+=np.linalg.matrix_power(C, i)
        # Sumamos las matrices de transición para cada cantidad de pasos
    return B

def resolver_v(B,w):
  # Función que resuelve el vector v de la ecuación v = B^(⁻1)w con LU
  # B: Matriz calculada a través de la sumatoria de los exponentes de C hasta r-1 pasos
  # w: Vector con el número total de visitas que recibió cada museo
  # Retorna: Un vector v con el número de personas de al museo
  L= calcularLU(B)[0] # Calculamos descomposición LU a partir de C y d
  U = calcularLU(B)[1] # Calculamos descomposición LU a partir de C y d
  Uv = scipy.linalg.solve_triangular(L,w,lower=True) # Primera inversión usando L
  v = scipy.linalg.solve_triangular(U,Uv,lower=False) # Segunda inversión usando U
  return v

def calcula_Norma_1_matriz(matriz): 
  # Función que calcula la máxima suma de absolutos por cada columna de una matriz, su norma 1
  max = 0
  filas = matriz.shape[0]
  columnas = matriz.shape[1]
  for j in range(columnas):
    suma = 0
    for i in range(filas):
      suma += abs(matriz[i,j])
    if suma >= max:
      max = suma
  return max

def calcula_Norma_1_vector(vector):
  #Función que calcula la norma 1 de un vector
  res = 0
  for i in vector:
    res += abs(i)
  return res

def calcular_inversa(matriz):
    #Función que calcula la inversa de una matriz
    #Matriz: Una matriz cuadrada inversible
    #Retorna: La inversión de la matriz
    dimension = matriz.shape[0]
    LU_de_matriz = calcularLU(matriz) #Calculamos el LU de matriz
    L_de_matriz = LU_de_matriz[0]
    U_de_matriz = LU_de_matriz[1]
    Identidad = np.identity(dimension) #Identidad para buscar inversa por propiedad: Matriz . Matriz(inversa) = Identidad
    Y = solve_triangular(L_de_matriz, Identidad, lower=True) # Paso intermedio para resolver sistema triangular por LU
    Inversa_de_matriz = solve_triangular(U_de_matriz, Y, lower=False) #Paso final para resolver sistema mediante la triangulación UY
 
    return Inversa_de_matriz

def calcular_cond_1(matriz):
    #Función que calcula el número condicional de norma 1 de una matriz
    inv_matriz = calcular_inversa(matriz) #Calculamos la inversa de la matriz
    norma_matriz = calcula_Norma_1_matriz(matriz) #Calculamos la norma 1 de la matriz
    norma_inv_matriz = calcula_Norma_1_matriz(inv_matriz) #Calculamos la norma 1 de la inversa de la matriz
    cond = norma_matriz * norma_inv_matriz #Multiplicamos ambas normas para sacar la condición
    return cond

##Funciones de visualización y graficación

def visualizador(matriz_A,alfa, cant_principales): #Función para construir los distintos mapas
    G = nx.from_numpy_array(matriz_A)
    factor_escala = 1e4 # Escalamos los nodos 10 mil veces para que sean bien visibles
    fig, ax = plt.subplots(figsize=(10, 10)) # Visualización de la red en el mapa
    barrios.to_crs("EPSG:22184").boundary.plot(color='gray',ax=ax) # Graficamos Los barrios
    pr = calcula_pagerank(matriz_A,alfa)# Este va a ser su score Page Rank. Ahora lo reemplazamos con un vector al azar
    pr = pr/pr.sum() # Normalizamos para que sume 1
    Nprincipales = cant_principales # Cantidad de principales
    principales = np.argsort(pr)[-Nprincipales:] # Identificamos a los N principales
    labels = {n: str(n) if i in principales else "" for i, n in enumerate(G.nodes)} # Nombres para esos nodos
    nx.draw_networkx(G,G_layout,node_size = pr*factor_escala, ax=ax,with_labels=False) # Graficamos red
    text_labels = nx.draw_networkx_labels(G, G_layout, labels=labels, font_size=6, font_color="k") # Agregamos los nombres


#Variamos los vecinos y calculamos su pagerank para cada m
def obtener_pagerank_variando_m(D):
    # Función para calcular el pagerank variando m en base a la matriz de distancia
    # D: Matriz distancia
    # Retorna: los 3 museos con más pagerank de cada m y sus pageranks normalizados
    #Nos guardamos los 3 museos principales y todos los pr en cada iteracion (o sea, por cada m tomamos los 3 principales)
    museos_principales = []
    pr_normalizados_totales = []
    for m in range(1,11):
        matriz_A = construye_adyacencia(D,m)
        pr = calcula_pagerank(matriz_A ,1/5) #Vemos el pagerank variando m
        pr = pr/pr.sum() #Normalizamos valores
        Nprincipales = 3 # Cantidad de Museos principales
        principales = np.argsort(pr)[-Nprincipales:] # Identificamos a los 3 museos principales
        museos_principales.append(principales)
        pr_normalizados_totales.append(pr)

    museos_principales = np.unique(np.array(museos_principales)) #Pasamos a un array y sacamos los repetidos
    pr_normalizados_totales = np.array(pr_normalizados_totales)


    return museos_principales, pr_normalizados_totales

def graficar_pagerank_variando_m(D):
    # Función para gráficar el pagerank en base a la matriz de distancia
    # D: Matriz distancia
    # Retorna: el gráfico de los museos con pagerank variando m
    #Nos guardamos los 3 museos principales y todos los pr en cada iteracion (o sea, por cada m tomamos los 3 principales)
    museos_principales, pr_normalizados_totales = obtener_pagerank_variando_m(D)
    pr_seleccionados = []
    #Seleccionamos el pr a lo largo de cada m de cada museo principal
    for indices_museos in museos_principales:
        pr_seleccionados.append(pr_normalizados_totales[:, indices_museos])

    plt.figure(figsize=(15, 12))
    # Graficamos todos los museos seleccionados
    for i, museo_id in enumerate(museos_principales):
        plt.plot(range(1, 11), pr_seleccionados[i], label=f'Museo {museo_id}: {museos["name"][museo_id]}')

    # Leyenda y referencias del mapa

    plt.title('Variación del PageRank de los Museos Principales variando m (m=1 a m=10)')
    plt.xlabel('m [cantidad de vecinos]')
    plt.ylabel('PageRank Normalizado')
    plt.xticks(range(1, 11))
    plt.grid(True)
    plt.legend(fontsize=8, loc="best")
    plt.show()

def obtener_pagerank_variando_alfa(D):    
    # Función para gráficar el pagerank en base a la matriz de distancia variando el alfa
    # D: Matriz distancia
    # Retorna: los 3 museos con más alfa de cada m y sus pageranks normalizados
    museos_principales = []
    pr_normalizados_totales = []
    for alfa in range(1,11):
        matriz_A = construye_adyacencia(D,5)
        pr = calcula_pagerank(matriz_A ,1/alfa) #Vemos el pagerank variando alfa
        pr = pr/pr.sum() #Normalizamos valores
        Nprincipales = 3 # Cantidad de Museos principales
        principales = np.argsort(pr)[-Nprincipales:] # Identificamos a los 3 museos principales
        museos_principales.append(principales)
        pr_normalizados_totales.append(pr)

    museos_principales = np.unique(np.array(museos_principales)) #Pasamos a un array y sacamos los repetidos
    pr_normalizados_totales = np.array(pr_normalizados_totales)


    return museos_principales, pr_normalizados_totales

def graficar_pagerank_variando_alfa(D):
    # Función para gráficar el pagerank en base a la matriz de distancia variando el alfa
    # D: Matriz distancia
    # Retorna: el gráfico de los museos con pagerank variando alfa
    museos_principales, pr_normalizados_totales = obtener_pagerank_variando_alfa(D)
    pr_seleccionados = []
    #Seleccionamos el pr a lo largo de cada alfa de cada museo principal
    for indices_museos in museos_principales:
        pr_seleccionados.append(pr_normalizados_totales[:, indices_museos])

    plt.figure(figsize=(15, 12))
    # Graficamos todos los museos seleccionados
    for i, museo_id in enumerate(museos_principales):
        plt.plot(range(1, 11), pr_seleccionados[i], label=f'Museo {museo_id}: {museos["name"][museo_id]}')

    plt.title(r'Variación del PageRank de los Museos Principales variando $\alpha$ ($\alpha$=1 a $\alpha$=1/10)')
    plt.xlabel(r'$\frac{1}{\alpha}$ [factor de amortiguamiento]')
    plt.ylabel('PageRank Normalizado')
    plt.xticks(range(1, 11))
    plt.grid(True)
    plt.legend(fontsize=8, loc="best")
    plt.show()