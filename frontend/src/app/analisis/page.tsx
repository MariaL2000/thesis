"use client";

import { useCallback, useState } from "react";
import { EmptyState, ErrorState, PageHeader, Panel, Spinner, Stat } from "@/components/ui/Primitives";
import { usePolling } from "@/hooks/usePolling";
import { useUserId } from "@/hooks/useUserId";
import { apiGet, ApiError } from "@/lib/api";
import { formatNumber } from "@/lib/format";
import type { ValidationStatus } from "@/lib/types";

const STEPS = [
  "Control de calidad",
  "Recorte de adaptadores con Cutadapt",
  "Filtrado por longitud y calidad",
  "Colapso de secuencias repetidas",
  "Identificación con miRBase y mature.fa",
  "Predicción de interacciones miRNA–mRNA",
  "Evidencias de PmiREN",
  "Análisis con Machine Learning",
];

export default function AnalysisPage() {
  const { userId, ready } = useUserId();
  const [data, setData] = useState<ValidationStatus | null>(null);
  const [error, setError] = useState<string | null>(null);

  const refresh = useCallback(async () => {
    if (!userId) return;
    try {
      const payload = await apiGet<ValidationStatus>(`/api/v1/validation-status/${userId}`);
      setData(payload);
      setError(null);
    } catch (err) {
      if (err instanceof ApiError && err.payload) {
        setData(err.payload as ValidationStatus);
        setError(err.message);
      } else {
        setError(err instanceof Error ? err.message : "No se pudo leer el estado.");
      }
    }
  }, [userId]);

  usePolling(Boolean(userId), refresh, 2500);

  return (
    <div>
      <PageHeader title="Análisis" description="Seguimiento del QC y del procesamiento que ejecuta el backend. Esta vista consulta el estado; no simula el avance." />
      {ready && !userId ? <EmptyState title="No hay análisis activo" detail="Sube primero los dos archivos de entrada." /> : null}
      {error ? <div className="mb-4"><ErrorState message={error} /></div> : null}
      {data?.status === "procesando" || data?.status === "pendiente" ? <Spinner label={data.mensaje || "Procesando secuencias"} /> : null}
      <ol className="mb-6 mt-4 grid gap-2 sm:grid-cols-2">
        {STEPS.map((step, index) => (
          <li key={step} className="rounded-md border border-line bg-surface px-3 py-2 text-sm">
            <span className="text-leaf">{index + 1}.</span> {step}
          </li>
        ))}
      </ol>
      {data ? (
        <div className="grid gap-4 lg:grid-cols-2">
          <Panel>
            <h2 className="text-lg font-medium">Resumen miRNA</h2>
            <dl>
              <Stat label="Lecturas totales" value={formatNumber(data.mirna_summary?.total_reads)} />
              <Stat label="Tras QC" value={formatNumber(data.mirna_summary?.reads_after_qc)} />
              <Stat label="Secuencias únicas" value={formatNumber(data.mirna_summary?.unique_sequences)} />
              <Stat label="Descartadas" value={formatNumber(data.mirna_summary?.discarded)} />
            </dl>
          </Panel>
          <Panel>
            <h2 className="text-lg font-medium">Resumen transcriptoma</h2>
            <dl>
              <Stat label="Transcritos" value={formatNumber(data.transcriptome_summary?.total_transcritos)} />
              <Stat label="Válidos" value={formatNumber(data.transcriptome_summary?.transcritos_validos)} />
              <Stat label="Longitud media" value={formatNumber(data.transcriptome_summary?.longitud_promedio_bp)} />
            </dl>
          </Panel>
          <Panel className="lg:col-span-2">
            <h2 className="text-lg font-medium">Cutadapt</h2>
            {data.cutadapt ? (
              <pre className="mt-3 overflow-x-auto text-xs text-muted">{JSON.stringify(data.cutadapt, null, 2)}</pre>
            ) : (
              <p className="mt-3 text-sm text-muted">Todavía no hay estadísticas de adaptador para este análisis.</p>
            )}
          </Panel>
        </div>
      ) : null}
    </div>
  );
}
