import type { ReactNode } from "react";

const ink = "#2c4c3a";
const sage = "#3f6b52";
const leaf = "#6d8f74";
const soft = "#e7efe8";
const paper = "#f6f7f4";

function Frame({ title, children }: { title: string; children: ReactNode }) {
  return (
    <figure className="rounded-lg border border-line bg-surface p-4">
      <svg viewBox="0 0 640 280" role="img" aria-label={title} className="h-auto w-full">
        <rect width="640" height="280" fill={paper} />
        {children}
      </svg>
      <figcaption className="mt-3 text-sm text-muted">{title}</figcaption>
    </figure>
  );
}

export function MirnaStructureFigure() {
  return (
    <Frame title="Estructura de un miRNA maduro: extremos 5′ y 3′, región seed y cuerpo 3′.">
      <text x="24" y="36" fill={ink} fontSize="16">miRNA maduro, 20–24 nt</text>
      {Array.from({ length: 21 }).map((_, index) => {
        const x = 36 + index * 27;
        const seed = index >= 1 && index <= 7;
        return (
          <g key={index}>
            <rect x={x} y="110" width="22" height="36" rx="3" fill={seed ? sage : soft} stroke={leaf} />
            <text x={x + 11} y="133" textAnchor="middle" fill={seed ? "#fff" : ink} fontSize="11">
              {index + 1}
            </text>
          </g>
        );
      })}
      <text x="36" y="96" fill={ink} fontSize="13">5′</text>
      <text x="590" y="96" fill={ink} fontSize="13">3′</text>
      <text x="90" y="180" fill={sage} fontSize="13">Seed, posiciones 2–8</text>
      <text x="300" y="180" fill={ink} fontSize="13">Región central y extremo 3′</text>
      <text x="36" y="230" fill="#5c6b62" fontSize="13">En plantas, el seed inicia el reconocimiento del mRNA diana.</text>
    </Frame>
  );
}

export function BiogenesisFigure() {
  const steps = [
    ["MIR", "Transcripción"],
    ["pri-miRNA", "Horquilla"],
    ["DCL1", "Corte nuclear"],
    ["HEN1", "Metilación"],
    ["HST", "Exportación"],
    ["AGO1", "miRISC"],
  ];
  return (
    <Frame title="Biogénesis vegetal: del gen MIR al complejo de silenciamiento.">
      {steps.map(([name, detail], index) => {
        const x = 24 + index * 102;
        return (
          <g key={name}>
            <rect x={x} y="90" width="88" height="78" rx="8" fill={index % 2 === 0 ? soft : "#fff"} stroke={leaf} />
            <text x={x + 44} y="124" textAnchor="middle" fill={ink} fontSize="14">{name}</text>
            <text x={x + 44} y="146" textAnchor="middle" fill="#5c6b62" fontSize="11">{detail}</text>
            {index < steps.length - 1 ? (
              <path d={`M${x + 90} 129 H${x + 100}`} stroke={sage} strokeWidth="2" />
            ) : null}
          </g>
        );
      })}
      <text x="24" y="210" fill="#5c6b62" fontSize="13">En plantas el procesamiento ocurre en el núcleo; no hay un homólogo de Drosha.</text>
    </Frame>
  );
}

export function BindingFigure() {
  return (
    <Frame title="Unión miRNA–mRNA: el sitio diana es el complemento del seed.">
      <text x="40" y="70" fill={ink} fontSize="14">miRNA 5′</text>
      <text x="150" y="70" fill={sage} fontSize="16" fontFamily="monospace">UGACAGA</text>
      <text x="280" y="70" fill={ink} fontSize="14">AGAGAGUGAGCAC 3′</text>
      <text x="168" y="120" fill={leaf} fontSize="18">| | | | | | |</text>
      <text x="40" y="160" fill={ink} fontSize="14">mRNA 3′</text>
      <text x="150" y="160" fill={sage} fontSize="16" fontFamily="monospace">ACUGUCU</text>
      <text x="280" y="160" fill={ink} fontSize="14">sitio complementario 5′</text>
      <text x="40" y="220" fill="#5c6b62" fontSize="13">El pipeline busca el complemento reverso del seed y después mide el dúplex completo.</text>
    </Frame>
  );
}

export function SilencingFigure() {
  return (
    <Frame title="Silenciamiento: corte del mRNA o represión de la traducción.">
      <rect x="40" y="70" width="150" height="70" rx="8" fill={soft} stroke={leaf} />
      <text x="115" y="100" textAnchor="middle" fill={ink} fontSize="14">miRISC</text>
      <text x="115" y="122" textAnchor="middle" fill="#5c6b62" fontSize="12">miRNA + AGO</text>
      <path d="M200 105 H270" stroke={sage} strokeWidth="2" />
      <rect x="280" y="40" width="150" height="60" rx="8" fill="#fff" stroke={leaf} />
      <text x="355" y="75" textAnchor="middle" fill={ink} fontSize="13">Corte del mRNA</text>
      <rect x="280" y="130" width="150" height="60" rx="8" fill="#fff" stroke={leaf} />
      <text x="355" y="165" textAnchor="middle" fill={ink} fontSize="13">Menos proteína</text>
      <path d="M440 70 H500" stroke={sage} strokeWidth="2" />
      <path d="M440 160 H500" stroke={sage} strokeWidth="2" />
      <text x="510" y="75" fill={ink} fontSize="13">Degradación</text>
      <text x="510" y="165" fill={ink} fontSize="13">Traducción frenada</text>
      <text x="40" y="240" fill="#5c6b62" fontSize="13">En plantas predomina el corte cuando la complementariedad es alta.</text>
    </Frame>
  );
}

export function PipelineFigure() {
  const steps = ["Carga", "Cutadapt", "QC", "Colapso", "miRBase", "Dianas", "PmiREN", "ML"];
  return (
    <Frame title="Pipeline de la herramienta, de las lecturas a la probabilidad del modelo.">
      {steps.map((step, index) => {
        const col = index % 4;
        const row = Math.floor(index / 4);
        const x = 36 + col * 150;
        const y = 50 + row * 100;
        return (
          <g key={step}>
            <rect x={x} y={y} width="120" height="56" rx="8" fill={soft} stroke={leaf} />
            <text x={x + 60} y={y + 34} textAnchor="middle" fill={ink} fontSize="14">{step}</text>
          </g>
        );
      })}
    </Frame>
  );
}

export function MlFigure() {
  return (
    <Frame title="Machine Learning: entrenamiento offline e inferencia sobre candidatos nuevos.">
      <rect x="30" y="50" width="170" height="80" rx="8" fill={soft} stroke={leaf} />
      <text x="115" y="85" textAnchor="middle" fill={ink} fontSize="14">PmiREN degradoma</text>
      <text x="115" y="107" textAnchor="middle" fill="#5c6b62" fontSize="12">etiquetas offline</text>
      <path d="M210 90 H260" stroke={sage} strokeWidth="2" />
      <rect x="270" y="50" width="150" height="80" rx="8" fill="#fff" stroke={leaf} />
      <text x="345" y="85" textAnchor="middle" fill={ink} fontSize="14">Modelo versionado</text>
      <text x="345" y="107" textAnchor="middle" fill="#5c6b62" fontSize="12">métricas de prueba</text>
      <path d="M430 90 H480" stroke={sage} strokeWidth="2" />
      <rect x="490" y="50" width="120" height="80" rx="8" fill={soft} stroke={leaf} />
      <text x="550" y="95" textAnchor="middle" fill={ink} fontSize="14">Inferencia</text>
      <rect x="150" y="170" width="340" height="60" rx="8" fill="#fff" stroke={leaf} />
      <text x="320" y="205" textAnchor="middle" fill={ink} fontSize="14">El análisis del usuario no reentrena el modelo</text>
    </Frame>
  );
}
