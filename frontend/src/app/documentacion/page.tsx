import { PageHeader, Panel } from "@/components/ui/Primitives";
import {
  BindingFigure,
  BiogenesisFigure,
  MirnaStructureFigure,
  MlFigure,
  PipelineFigure,
  SilencingFigure,
} from "@/components/illustrations/ScientificFigures";
import { REFERENCES } from "@/content/references";
import { SCIENCE_SECTIONS } from "@/content/science";

export default function DocumentationPage() {
  return (
    <div>
      <PageHeader
        title="Documentación científica"
        description="Apartados sobre microARN vegetales, métodos de predicción y el alcance de esta herramienta. Las afirmaciones remiten a la bibliografía del final."
      />
      <div className="mb-8 grid gap-4">
        <MirnaStructureFigure />
        <BiogenesisFigure />
        <BindingFigure />
        <SilencingFigure />
        <PipelineFigure />
        <MlFigure />
      </div>
      <div className="space-y-4">
        {SCIENCE_SECTIONS.map((section) => (
          <Panel key={section.id}>
            <h2 className="text-xl font-medium">{section.title}</h2>
            {section.body.map((paragraph) => (
              <p key={paragraph} className="mt-3 text-sm leading-7 text-ink">{paragraph}</p>
            ))}
          </Panel>
        ))}
      </div>
      <Panel className="mt-6">
        <h2 className="text-xl font-medium">Bibliografía</h2>
        <ol className="mt-4 list-decimal space-y-3 pl-5 text-sm leading-6">
          {REFERENCES.map((reference) => (
            <li key={reference.id}>{reference.iso690}</li>
          ))}
        </ol>
      </Panel>
    </div>
  );
}
