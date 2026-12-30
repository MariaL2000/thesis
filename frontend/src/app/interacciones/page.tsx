"use client";

import { useCallback, useState } from "react";
import { Button, EmptyState, ErrorState, PageHeader, Panel, Spinner, Stat } from "@/components/ui/Primitives";
import { BindingFigure } from "@/components/illustrations/ScientificFigures";
import { usePolling } from "@/hooks/usePolling";
import { useUserId } from "@/hooks/useUserId";
import { apiGet, apiPostForm, apiUrl, ApiError } from "@/lib/api";
import { formatMetric, formatNumber } from "@/lib/format";
import type { InteractionRow, InteractionStats } from "@/lib/types";

export default function InteractionsPage() {
  const { userId } = useUserId();
  const [stats, setStats] = useState<InteractionStats | null>(null);
  const [rows, setRows] = useState<InteractionRow[]>([]);
  const [total, setTotal] = useState(0);
  const [query, setQuery] = useState("");
  const [labelSource, setLabelSource] = useState("");
  const [error, setError] = useState<string | null>(null);
  const [busy, setBusy] = useState(false);

  const refresh = useCallback(async () => {
    if (!userId) return;
    try {
      const summary = await apiGet<InteractionStats>(`/api/v1/interaction/estadisticas-interaccion/${userId}`);
      setStats(summary);
      if (summary.status === "completado") {
        const params = new URLSearchParams({ limit: "50", offset: "0" });
        if (query) params.set("q", query);
        if (labelSource) params.set("label_source", labelSource);
        const list = await apiGet<{ total: number; items: InteractionRow[] }>(`/api/v1/interaction/resultados/${userId}?${params}`);
        setRows(list.items);
        setTotal(list.total);
      }
      setError(null);
    } catch (err) {
      if (err instanceof ApiError && err.status === 404) {
        setStats(null);
        setError(null);
      } else {
        setError(err instanceof Error ? err.message : "No se pudieron leer las interacciones.");
      }
    }
  }, [userId, query, labelSource]);

  usePolling(Boolean(userId), refresh, 2500);

  async function start() {
    if (!userId) return;
    setBusy(true);
    try {
      const form = new FormData();
      form.set("user_id", String(userId));
      form.set("max_pares_por_mirna", "5");
      await apiPostForm("/api/v1/interaction/calcular-interacciones", form);
      await refresh();
    } catch (err) {
      setError(err instanceof Error ? err.message : "No se pudo iniciar el cálculo.");
    } finally {
      setBusy(false);
    }
  }

  return (
    <div>
      <PageHeader title="Interacciones" description="Sitios candidatos miRNA–mRNA, características de unión y evidencia disponible. El cálculo lo hace el backend." />
      {!userId ? <EmptyState title="No hay análisis activo" detail="Identifica primero los miRNA." /> : null}
      {error ? <div className="mb-4"><ErrorState message={error} /></div> : null}
      <div className="mb-4 flex flex-wrap gap-3">
        <Button onClick={start} disabled={!userId || busy}>Calcular interacciones</Button>
        {userId ? (
          <>
            <a className="rounded-md border border-line px-4 py-2 text-sm" href={apiUrl(`/api/v1/interaction/resultados/${userId}/csv`)}>Descargar CSV</a>
            <a className="rounded-md border border-line px-4 py-2 text-sm" href={apiUrl(`/api/v1/report/${userId}/pdf`)}>Descargar PDF</a>
          </>
        ) : null}
      </div>
      {stats?.status === "cargando" ? <Spinner label={stats.progress_message || "Prediciendo interacciones"} /> : null}
      {stats?.resumen_estadistico ? (
        <Panel className="mb-4">
          <dl className="grid gap-2 sm:grid-cols-2">
            <Stat label="Candidatos" value={formatNumber(stats.resumen_estadistico.total_candidatos)} />
            <Stat label="Sin etiqueta" value={formatNumber(stats.resumen_estadistico.unlabeled)} />
            <Stat label="Negativos sintéticos" value={formatNumber(stats.resumen_estadistico.synthetic_negatives)} />
          </dl>
        </Panel>
      ) : null}
      <div className="mb-4"><BindingFigure /></div>
      <div className="mb-4 grid gap-3 sm:grid-cols-2">
        <input className="rounded-md border border-line px-3 py-2 text-sm" placeholder="Buscar miRNA, mRNA o gen" value={query} onChange={(e) => setQuery(e.target.value)} />
        <select className="rounded-md border border-line px-3 py-2 text-sm" value={labelSource} onChange={(e) => setLabelSource(e.target.value)}>
          <option value="">Toda la evidencia</option>
          <option value="degradome">degradome</option>
          <option value="unlabeled">unlabeled</option>
          <option value="synthetic_negative">synthetic_negative</option>
        </select>
      </div>
      <p className="mb-2 text-sm text-muted">{total} resultados</p>
      <div className="overflow-x-auto rounded-lg border border-line bg-surface">
        <table className="min-w-full text-left text-sm">
          <thead className="border-b border-line text-muted">
            <tr>
              <th className="px-3 py-2">miRNA</th>
              <th className="px-3 py-2">mRNA</th>
              <th className="px-3 py-2">Complementariedad</th>
              <th className="px-3 py-2">ΔG</th>
              <th className="px-3 py-2">Seed</th>
              <th className="px-3 py-2">Evidencia</th>
              <th className="px-3 py-2">Probabilidad</th>
            </tr>
          </thead>
          <tbody>
            {rows.map((row) => (
              <tr key={row.id} className="border-b border-line last:border-0">
                <td className="px-3 py-2">{row.mirna_id}</td>
                <td className="px-3 py-2">{row.mrna_id}</td>
                <td className="px-3 py-2">{formatMetric(row.complementarity)}</td>
                <td className="px-3 py-2">{formatMetric(row.delta_g)}</td>
                <td className="px-3 py-2">{row.seed_match ? "Sí" : "No"}</td>
                <td className="px-3 py-2">{row.label_source || "No disponible"}</td>
                <td className="px-3 py-2">{formatMetric(row.ml_probability)}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </div>
  );
}
