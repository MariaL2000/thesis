import { PageHeader, Panel } from "@/components/ui/Primitives";
import { PipelineFigure } from "@/components/illustrations/ScientificFigures";

const GITHUB = "https://github.com/MariaL2000/thesis";

export default function AboutPage() {
  return (
    <div>
      <PageHeader
        title="About"
        description="Objetivo, arquitectura y límites del pipeline de interacción miRNA–mRNA."
      />
      <div className="space-y-4">
        <Panel>
          <h2 className="text-lg font-medium">Objetivo</h2>
          <p className="mt-2 text-sm leading-7">
            La herramienta prioriza interacciones miRNA–mRNA a partir de small RNA-seq y un transcriptoma, con interés en condiciones de estrés como la sequía. El problema es pasar de lecturas crudas a candidatos interpretables, sin tratar una predicción como si fuera evidencia experimental.
          </p>
        </Panel>
        <Panel>
          <h2 className="text-lg font-medium">Arquitectura</h2>
          <p className="mt-2 text-sm leading-7">
            El frontend Next.js consume la API FastAPI. Las secuencias, índices, modelos y gráficos viven en disco. La base de datos guarda usuarios, jobs, resúmenes, miRNA identificados, candidatos y corridas de inferencia. El entrenamiento del modelo es offline; el análisis online solo infiere.
          </p>
        </Panel>
        <Panel>
          <h2 className="text-lg font-medium">Tecnologías</h2>
          <p className="mt-2 text-sm leading-7">
            Next.js, React y Tailwind CSS en la interfaz. FastAPI, SQLAlchemy, Cutadapt, Biopython, scikit-learn y Matplotlib en el backend.
          </p>
        </Panel>
        <Panel>
          <h2 className="text-lg font-medium">Etapas</h2>
          <p className="mt-2 text-sm leading-7">
            Carga y validación, recorte de adaptador, QC y colapso, identificación contra miRBase, búsqueda de sitios por complemento reverso del seed, cálculo de complementariedad y ΔG, contraste con evidencia PmiREN cuando el par está en el índice local, e inferencia con el modelo versionado.
          </p>
        </Panel>
        <Panel>
          <h2 className="text-lg font-medium">Bases de datos y Machine Learning</h2>
          <p className="mt-2 text-sm leading-7">
            miRBase aporta mature.fa. PmiREN aporta el conjunto de entrenamiento con positivos de degradoma. El modelo de producción publica accuracy, precision, recall, F1 y ROC-AUC del conjunto de prueba. Esas métricas no se recalculan sobre la muestra del usuario, porque esa muestra no trae etiquetas de degradoma.
          </p>
        </Panel>
        <Panel>
          <h2 className="text-lg font-medium">Alcance y limitaciones</h2>
          <p className="mt-2 text-sm leading-7">
            El ΔG es una estimación. Los negativos de entrenamiento son sintéticos. Un candidato con probabilidad alta sigue siendo una priorización computacional. La confirmación experimental queda fuera de esta plataforma.
          </p>
        </Panel>
        <PipelineFigure />
        <p className="text-sm">
          Repositorio:{" "}
          <a className="font-medium text-sage underline" href={GITHUB} target="_blank" rel="noreferrer">
            {GITHUB}
          </a>
        </p>
      </div>
    </div>
  );
}
