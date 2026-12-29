# Tarea Evaluable 02 - Priorización de variantes con Snakemake  
*Bioinformática y Análisis Genómico - Grado en Bioquímica, 4º curso (2026/2027)*

Flujo de trabajo en Snakemake que prioriza las posibles variantes causantes de la enfermedad de un probando a partir del exoma del trío. Aplica de forma sucesiva una serie de filtros: calidad del genotipo, frecuencia poblacional, efecto previsto, modelo de herencia en el trío y parecido con el fenotipo del paciente, y ordena las variantes resultantes según una puntuación. 

## Grupo
| Miembro | Cuenta de GitHub |
|---|---|
| Ángela del Rocío De La Rosa Ruiz | @angderui |
| Lucía Domínguez García | @Lusipu  |
| Ana Elena Fernández Fernández | @anaelenaff |

**Caso asignado:** G05

## Lenguaje y software utilizado
Todos los scripts del flujo están escritos en **Python**, utilizando **Snakemake** como gestor de flujos de trabajo y **Conda** como gestor de paquetes y entornos virtuales.

## Instrucciones de ejecución del flujo
Se necesita Linux, macOS o Windows con WSL, con Git y Conda instalados. También se necesita conexión a internet para crear los entornos en la primera ejecución de Snakemake, y para descargar las anotaciones gen-fenotipo de HPO. 

### 1. Clonar el repositorio de GitHub y entrar en la carpeta

```bash
git clone https://github.com/angderui/grupoAD-AF-LD_tarea_evaluable_02.git      
cd grupoAD-AF-LD_tarea_evaluable_02                              
```

### 2. Colocar los datos del caso
El archivo `G05.tar.gz` con los datos del caso se descarga del aula virtual. Desde la raíz del proyecto, se ejecuta el siguiente comando, sustituyendo `~/Descargas` por la ruta de la carpeta donde se haya guardado:

```bash
mkdir -p data && tar -xzf ~/Descargas/G05.tar.gz -C data/                    
```


La carpeta `data/G05/` resultante debe contener:

```
G05.ped                            # pedigrí
G05.trio.vep.vcf.gz ( + .tbi)      # exoma del trío, llamado y anotado
historia_clinica.md                # historia del paciente, con sus síntomas en términos HPO
informe_calidad.html               # informe de calidad del laboratorio (MultiQC)
```

### 3. Crear y activar el entorno mínimo con Snakemake

```bash
conda env create -p ./.venv -f environment.yml
conda activate ./.venv
```

### 4. Ejecutar el flujo desde la raíz del proyecto
El perfil `workflow/profiles/default/config.yaml` activa Conda y fija el número de núcleos en 4, así que basta con lanzar `snakemake` para la ejecución del proyecto. 

```bash
snakemake -n                                                 # dry-run: qué se va a ejecutar
snakemake                                                    # ejecutar
snakemake results/G05/filtered/qc.tsv                        # ejecutar solo hasta una salida
snakemake --rulegraph | dot -Tpng > results/rulegraph.png    # grafo de reglas
snakemake --lint                                             # revisar buenas prácticas
```

## Estructura del proyecto

```
grupoAD-AF-LD_tarea_evaluable_02
├── README.md  
├── GITHUB.txt                                # enlace al repositorio
├── informe.pdf
├── environment.yml                           # .yml del entorno de Conda mínimo para lanzar Snakemake
├── .gitignore    
├── config/
│   └── config.yaml                           # parámetros (grupo, términos HPO, umbrales y pesos)
├── data/G05                                  # datos del caso: G05.ped, G05.trio.vep.vcf.gz (+ .tbi), historia_clinica.md e informe_calidad.html
├── logs/G05                                  # generado por el flujo: un log por regla 
├── resources/                                # generado por el flujo: anotaciones gen-fenotipo de HPO
├── results/G05                               # generado por el flujo
├── workflow/
│   ├── Snakefile                             # rule all + include
│   ├── envs/                                 # entornos Conda de las reglas (bcftools, curl, python)
│   ├── profiles/default/config.yaml          # opciones de ejecución por defecto (Conda, 4 núcleos).
│   ├── rules/                                # common.smk, table.smk, filters.smk, ranking.smk            
│   └── scripts/                              # un script por regla; common.py con funciones auxiliares compartidas
```

## Dónde quedan los resultados
Todo lo que genera el flujo está en `results/G05`, `logs/G05` y `resources/`. 

| Resultado | Ruta |
|---|---|
| Tabla de variantes obtenida del VCF | `results/G05/table.tsv.gz` |
| Variantes que superan el control de calidad | `results/G05/filtered/qc.tsv` |

| Variantes raras con efecto o ClinVar | `results/G05/filtered/rare_damaging.tsv` |
| Variantes de cada modelo de herencia | `results/G05/models/{model}.tsv` |
| Puntuación de fenotipo por gen | `results/G05/phenotype/gene_scores.tsv` |
| Candidatas ordenadas por puntuación | `results/G05/candidates.tsv` |
| Embudo de filtrado (tabla y figura) | `results/G05/plots/funnel.tsv` y `results/G05/plots/funnel.png` |
| Grafo de reglas | `results/rulegraph.png` |
| Anotaciones gen-fenotipo descargadas | `resources/genes_to_phenotype.txt` |
| Registros de ejecución | `logs/G05/` |

## Decisiones metodológicas
- TODO

## Contribuciones
El reparto de tareas entre los miembros del grupo es el siguiente: 


TODO: Añadir quién hace el Bloque E

### Ángela del Rocío De La Rosa Ruiz (@angderui) 
- Inicialización del proyecto: creación del repositorio en GitHub y estructura inicial.
- Regla `frequency_impact` y su script (Bloque C).
- Reglas `download_hpo_genes`, `phenotype_match`, `rank_candidates` y `funnel_plot`, con sus scripts (Bloque C).
- Secciones del informe (Bloque D): TODO

### Lucía Domínguez García (@Lusipu) 
- Regla `inheritance` con el comodín `{model}` y su script: modelos `de_novo`, `recessive_hom` y `comp_het` (Bloque B).
- Secciones del informe (Bloque D): TODO

### Ana Elena Fernández Fernández (@anaelenaff) 
- Inicialización del proyecto: Configuración del `.gitignore` y arhcivos `.gitkeep`.
- Configuración del `Snakefile`: Añadir `results/{group}/models/{model}.tsv` con expand (Bloque B).
- `wildcard_constraints` en common.smk para `model` (Bloque B).
- Funciones comunes del script `common.py`: `read_ped`, `to_float` y `is_clinvar_plp`.
- Regla `genotype_qc` en `filters.smk` y su script `genotype_qc.py` (Bloque A).
- README.md completo (Bloque A).
- Creación de `GITHUB.txt` con el enlace al repositorio de GitHub.
- Secciones del informe (Bloque D): TODO 

TODO: Revisar contribuciones cuando esté el trabajo más avanzado