"use client";

import Link from "next/link";
import { useEffect, useState } from "react";
import { EmptyState, ErrorState, PageHeader, Panel, Stat } from "@/components/ui/Primitives";
import { PipelineFigure } from "@/components/illustrations/ScientificFigures";
import { useUserId } from "@/hooks/useUserId";
import { apiGet, ApiError } from "@/lib/api";
import { formatMetric } from "@/lib/format";
import type { ModelStatus, ValidationStatus } from "@/lib/types";

export default function DashboardPage() {
  const { userId, ready } = useUserId();
  const [health, setHealth] = useState<string>("Comprobando API…");
  const [model, setModel] = useState<ModelStatus | null>(null);
  const [validation, setValidation] = useState<ValidationStatus | null>(null);
  const [error, setError] = useState<string | null>(null);

  useEffect(() => {
    let cancelled = false;
    async function load() {
      try {
        const [healthPayload, modelPayload] = await Promise.all([
          apiGet<{ status: string; model_version?: string | null }>("/health"),
          apiGet<ModelStatus>("/api/v1/ml/modelo-status"),
        ]);
        if (cancelled) return;
        setHealth(healthPayload.status === "ok" ? "API disponible" : healthPayload.status);
        setModel(modelPayload);
        if (userId) {
          try {
            const status = await apiGet<ValidationStatus>(`/api/v1/validation-status/${userId}`);
            if (!cancelled) setValidation(status);
          } catch (err) {
            if (err instanceof ApiError && err.status === 422) {
              setValidation(err.payload as ValidationStatus);
            } else if (!cancelled) {
              setValidation(null);
            }
          }
        }
        setError(null);
      } catch (err) {
        if (!cancelled) setError(err instanceof Error ? err.message : "No se pudo contactar la API.");
      }
    }
    load();
    return () => {
      cancelled = true;
    };
  }, [userId]);

  const best = model?.latest_metrics_file?.best_model;
  const metrics = best ? model?.latest_metrics_file?.metrics?.[best] : undefined;

  return (
    <div>
      <PageHeader
        title="Dashboard"
        description="Estado de la API, del modelo de producción y del análisis en curso. Los datos salen de los endpoints reales del backend."
      />
      {error ? <ErrorState message={error} /> : null}
      <div className="grid gap-4 lg:grid-cols-2">
        <Panel>
          <h2 className="text-lg font-medium">Sistema</h2>
          <dl className="mt-2">
            <Stat label="Backend" value={health} />
            <Stat label="Modelo" value={model?.available ? "Disponible" : model?.error || "No disponible"} />
            <Stat label="Versión" value={model?.version || "No disponible"} />
            <Stat label="Algoritmo" value={model?.model_name || "No disponible"} />
            <Stat label="F1 de prueba" value={formatMetric(typeof metrics?.f1 === "number" ? metrics.f1 : null)} />
            <Stat label="ROC-AUC de prueba" value={formatMetric(typeof metrics?.roc_auc === "number" ? metrics.roc_auc : null)} />
          </dl>
        </Panel>
        <Panel>
          <h2 className="text-lg font-medium">Análisis actual</h2>
          {!ready ? <p className="mt-3 text-sm text-muted">Leyendo sesión local…</p> : null}
          {ready && !userId ? (
            <div className="mt-4">
              <EmptyState title="Todavía no hay un análisis" detail="Carga el small RNA-seq y el transcriptoma para crear un usuario de trabajo." />
              <Link href="/carga" className="mt-4 inline-block text-sm font-medium text-sage">Ir a carga de datos</Link>
            </div>
          ) : null}
          {userId ? (
            <dl className="mt-2">
              <Stat label="Usuario" value={String(userId)} />
              <Stat label="Validación" value={validation?.status || "Sin consulta"} />
              <Stat label="Mensaje" value={validation?.mensaje || "No disponible"} />
              <Stat label="Lecturas miRNA" value={validation?.mirna_summary ? String(validation.mirna_summary.total_reads) : "No disponible"} />
              <Stat label="Transcritos válidos" value={validation?.transcriptome_summary?.transcritos_validos != null ? String(validation.transcriptome_summary.transcritos_validos) : "No disponible"} />
            </dl>
          ) : null}
        </Panel>
      </div>
      <div className="mt-6">
        <PipelineFigure />
      </div>
    </div>
  );
}
