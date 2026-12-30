import { cite } from "@/content/references";

export const SCIENCE_SECTIONS = [
  {
    id: "que-son",
    title: "¿Qué son los microARN?",
    body: [
      `Los microARN (miRNA) son ARN pequeños no codificantes. En plantas, los miRNA maduros miden habitualmente entre 20 y 24 nucleótidos y regulan otros ARN por complementariedad de secuencia ${cite("ding2012")}.`,
      `Se distinguen de otros ARN pequeños por su biogénesis, no solo por su tamaño o por su efecto ${cite("ding2012", "bologna2014")}. Su función conocida incluye el desarrollo, la proliferación y la respuesta a estrés ${cite("ding2012")}.`,
    ],
  },
  {
    id: "biogenesis",
    title: "Biogénesis de los miRNA vegetales",
    body: [
      `Los genes MIR se transcriben, en general, por la ARN polimerasa II y producen un pri-miRNA con una horquilla imperfecta. En Arabidopsis, DCL1 realiza la mayor parte del procesamiento; las plantas no tienen un homólogo de Drosha ${cite("ding2012")}.`,
      `El dúplex miRNA/miRNA* se metila en el extremo 3′ por HEN1, lo que lo estabiliza, y HASTY participa en su salida hacia el citoplasma. La hebra guía se carga en una proteína ARGONAUTE, con frecuencia AGO1, y forma el complejo de silenciamiento ${cite("ding2012", "bologna2014")}.`,
    ],
  },
  {
    id: "silenciamiento",
    title: "Mecanismos de regulación génica",
    body: [
      `En plantas, un miRNA puede silenciar su diana por corte endonucleolítico del mRNA o por represión de la traducción. El corte es frecuente cuando el emparejamiento es alto o casi perfecto ${cite("ding2012")}.`,
      `Dai y colaboradores subrayan que el reconocimiento vegetal no se reduce a un emparejamiento perfecto: también se han descrito represión traduccional y excepciones al criterio estricto del seed ${cite("dai2011")}.`,
    ],
  },
  {
    id: "dianas",
    title: "Reconocimiento de genes diana",
    body: [
      `La complementariedad entre el miRNA y el sitio diana condiciona la estabilidad del dúplex y es el criterio central de muchos métodos de predicción ${cite("ding2012", "dai2011")}. El seed, en torno a las posiciones 2–8, reduce falsos positivos, aunque hay dianas funcionales con desapareamientos o balanceos G-U en esa región ${cite("ding2012")}.`,
      `También importan la región central, el extremo 3′ del miRNA y la posible presencia de más de un sitio en el mismo mRNA ${cite("ding2012", "dai2011")}.`,
    ],
  },
  {
    id: "estres",
    title: "Desarrollo vegetal y respuesta a estrés",
    body: [
      `Los miRNA participan en el desarrollo y en la respuesta a estrés biótico y abiótico ${cite("ding2012")}. Por eso un análisis de interacción miRNA–mRNA es útil cuando se estudia una condición como la sequía: cambia la abundancia de reguladores y de sus transcritos diana.`,
    ],
  },
  {
    id: "importancia",
    title: "Por qué estudiar las interacciones miRNA–mRNA",
    body: [
      `Identificar la diana permite pasar de una lista de miRNA expresados a una hipótesis de regulación. Las revisiones del área coinciden en que la predicción computacional es necesaria, pero incompleta si no se contrasta con evidencia experimental ${cite("ding2012", "dai2011")}.`,
    ],
  },
  {
    id: "metodos",
    title: "Métodos computacionales",
    body: [
      `Las herramientas de predicción en plantas combinan complementariedad, energía del dúplex, a veces conservación, y filtros del seed. Entre las citadas en la literatura están psRNATarget, TAPIR y TargetFinder ${cite("ding2012", "dai2011")}.`,
      `Esta plataforma recorta adaptadores con Cutadapt ${cite("martin2011")}, identifica miRNA contra mature.fa de miRBase ${cite("kozomara2019")} y calcula complementariedad y una estimación de ΔG antes de puntuar candidatos con un modelo entrenado offline.`,
    ],
  },
  {
    id: "bases",
    title: "Bases de datos biológicas",
    body: [
      `miRBase cataloga secuencias de miRNA y es la referencia de mature.fa usada aquí para identificar lecturas ${cite("kozomara2019")}.`,
      `PmiREN es una enciclopedia de miRNA vegetales con anotación de dianas apoyadas, cuando existen, por secuenciación PARE ${cite("guo2019")}. El entrenamiento de este proyecto usa evidencia de degradoma procedente de ese recurso. miRTarBase no se usa en la versión actual porque su cobertura vegetal es insuficiente para este objetivo.`,
    ],
  },
  {
    id: "evidencia",
    title: "Predicción computacional y evidencia experimental",
    body: [
      `Una predicción propone un par candidato. La evidencia experimental, como el degradoma o PARE, observa fragmentos compatibles con un corte guiado por miRNA ${cite("ding2012", "guo2019")}.`,
      `La ausencia de un par en una base de datos no demuestra que la interacción no exista. Por eso los candidatos sin evidencia se conservan como no etiquetados, y los negativos de entrenamiento son sintéticos documentados, no controles de laboratorio.`,
    ],
  },
  {
    id: "ml",
    title: "Machine Learning en la predicción de interacciones",
    body: [
      `Dai y colaboradores señalan que el aprendizaje automático y la integración de degradoma y transcriptoma son direcciones necesarias para mejorar la predicción de dianas vegetales ${cite("dai2011")}.`,
      `Aquí el modelo se entrena fuera de línea con pares positivos de degradoma y negativos sintéticos. En cada análisis nuevo solo se infiere: se asigna una probabilidad a candidatos ya calculados. Las métricas publicadas corresponden al conjunto de prueba del entrenamiento, no a la muestra del usuario.`,
    ],
  },
  {
    id: "limites",
    title: "Limitaciones y perspectivas",
    body: [
      `La búsqueda depende del seed y de una estimación de energía, no de una medida termodinámica experimental. Los negativos sintéticos no equivalen a interacciones descartadas en el laboratorio. Un histograma de complementariedad describe los candidatos; no mide la precisión biológica del modelo.`,
      `Como perspectiva, Ding y colaboradores plantean revisar las reglas del seed y combinar predicción con evidencia experimental ${cite("ding2012")}. Dai y colaboradores insisten en integrar expresión y reducir falsos negativos ${cite("dai2011")}.`,
    ],
  },
];
