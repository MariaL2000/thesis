"use client";

import { useCallback, useEffect, useState } from "react";
import { Button, ErrorState, PageHeader, Panel, Spinner, Stat } from "@/components/ui/Primitives";
import { MlFigure } from "@/components/illustrations/ScientificFigures";
import { usePolling } from "@/hooks/usePolling";
import { useUserId } from "@/hooks/useUserId";
import { apiGet, apiPost } from "@/lib/api";
import { formatMetric } from "@/lib/format";
import type { InteractionRow, MlMetrics, ModelStatus } from "@/lib/types";

export default function MlPage() {
  const { userId } = useUserId();
  const [model, setModel] = useState<ModelStatus | null>(null);
  const [metrics, setMetrics] = useState<MlMetrics | null>(null);
  const [rows, setRows] = useState<InteractionRow[]>([]);
  const [error, setError] = useState<string | null>(null);
  const [busy, setBusy] = useState(false);

  useEffect(() => {
    apiGet<ModelStatus>("/api/v1/ml/modelo-status")
      .then(setModel)
      .catch((err) => setError(err instanceof Error ? err.message : "No se pudo leer el modelo."));
  }, []);

  const refresh = useCallback(async () => {
    if (!userId) return;
    try {
      const payload = await apiGet<MlMetrics>(`/api/v1/ml/metricas/${userId}`);
      setMetrics(payload);
      const list = await apiGet<{ items: InteractionRow[] }>(`/api/v1/interaction/resultados/${userId}?limit=20&offset=0`);
      setRows(list.items);
      setError(null);
    } catch (err) {
      setError(err instanceof Error ? err.message : "No se pudieron leer las métricas.");
    }
  }, [userId]);

  usePolling(Boolean(userId), refresh, 3000);

  async function predict() {
    if (!userId) return;
    setBusy(true);
    try {
      await apiPost(`/api/v1/ml/predecir-interacciones/${userId}`);
      await refresh();
    } catch (err) {
      setError(err instanceof Error ? err.message : "No se pudo iniciar la inferencia.");
    } finally {
      setBusy(false);
    }
  }

  const best = model?.latest_metrics_file?.best_model;
  const block = best ? model?.latest_metrics_file?.metrics?.[best] : undefined;
  const run = metrics?.runs?.[0];

  return (
    <div>
      <PageHeader title="Machine Learning" description="Estado del modelo de producción, métricas de la prueba offline y probabilidades asignadas a los candidatos. Si un valor es null, se indica que no está disponible." />
      {error ? <div className="mb-4"><ErrorState message={error} /></div> : null}
      <div className="mb-4"><MlFigure /></div>
      <div className="grid gap-4 lg:grid-cols-2">
        <Panel>
          <h2 className="text-lg font-medium">Modelo</h2>
          <dl>
            <Stat label="Estado" value={model?.status || "No disponible"} />
            <Stat label="Versión" value={model?.version || "No disponible"} />
            <Stat label="Algoritmo" value={model?.model_name || best || "No disponible"} />
            <Stat label="Umbral" value={formatMetric(model?.threshold ?? null)} />
          </dl>
        </Panel>
        <Panel>
          <h2 className="text-lg font-medium">Métricas de evaluación</h2>
          <dl>
            <Stat label="Accuracy" value={formatMetric(numberOrNull(block?.accuracy) ?? run?.accuracy)} />
            <Stat label="Precision" value={formatMetric(numberOrNull(block?.precision) ?? run?.precision)} />
            <Stat label="Recall" value={formatMetric(numberOrNull(block?.recall) ?? run?.recall)} />
            <Stat label="F1" value={formatMetric(numberOrNull(block?.f1) ?? run?.f1_score)} />
            <Stat label="ROC-AUC" value={formatMetric(numberOrNull(block?.roc_auc) ?? run?.roc_auc)} />
            <Stat label="PR-AUC" value={formatMetric(numberOrNull(block?.average_precision) ?? run?.pr_auc)} />
          </dl>
        </Panel>
      </div>
      <div className="mt-4">
        <Button onClick={predict} disabled={!userId || busy}>Ejecutar inferencia</Button>
        {busy ? <div className="mt-3"><Spinner label="Generando resultados" /></div> : null}
      </div>
      <div className="mt-6 overflow-x-auto rounded-lg border border-line bg-surface">
        <table className="min-w-full text-left text-sm">
          <thead className="border-b border-line text-muted">
            <tr>
              <th className="px-3 py-2">miRNA</th>
              <th className="px-3 py-2">mRNA</th>
              <th className="px-3 py-2">Probabilidad</th>
              <th className="px-3 py-2">Evidencia</th>
              <th className="px-3 py-2">Versión</th>
            </tr>
          </thead>
          <tbody>
            {rows.map((row) => (
              <tr key={row.id} className="border-b border-line last:border-0">
                <td className="px-3 py-2">{row.mirna_id}</td>
                <td className="px-3 py-2">{row.mrna_id}</td>
                <td className="px-3 py-2">{formatMetric(row.ml_probability)}</td>
                <td className="px-3 py-2">{row.label_source}</td>
                <td className="px-3 py-2">{row.model_version || "No disponible"}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </div>
  );
}

function numberOrNull(value: unknown): number | null {
  return typeof value === "number" ? value : null;
}
