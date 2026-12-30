"use client";

import { useCallback, useState } from "react";
import { Button, EmptyState, ErrorState, PageHeader, Panel, Spinner, Stat } from "@/components/ui/Primitives";
import { usePolling } from "@/hooks/usePolling";
import { useUserId } from "@/hooks/useUserId";
import { apiGet, apiPostForm, apiUrl } from "@/lib/api";
import { formatNumber } from "@/lib/format";
import type { MirnaRow, MirnaStats } from "@/lib/types";

export default function MirnasPage() {
  const { userId } = useUserId();
  const [stats, setStats] = useState<MirnaStats | null>(null);
  const [rows, setRows] = useState<MirnaRow[]>([]);
  const [total, setTotal] = useState(0);
  const [query, setQuery] = useState("");
  const [matchType, setMatchType] = useState("");
  const [error, setError] = useState<string | null>(null);
  const [busy, setBusy] = useState(false);

  const refresh = useCallback(async () => {
    if (!userId) return;
    try {
      const summary = await apiGet<MirnaStats>(`/api/v1/mirbase/estadisticas-clasificacion/${userId}`);
      setStats(summary);
      if (summary.status === "completado") {
        const params = new URLSearchParams({ limit: "50", offset: "0" });
        if (query) params.set("q", query);
        if (matchType) params.set("match_type", matchType);
        const list = await apiGet<{ total: number; items: MirnaRow[] }>(`/api/v1/mirbase/resultados/${userId}?${params}`);
        setRows(list.items);
        setTotal(list.total);
      }
      setError(null);
    } catch (err) {
      setError(err instanceof Error ? err.message : "No se pudieron leer los miRNA.");
    }
  }, [userId, query, matchType]);

  usePolling(Boolean(userId), refresh, 2500);

  async function start() {
    if (!userId) return;
    setBusy(true);
    try {
      const form = new FormData();
      form.set("user_id", String(userId));
      await apiPostForm("/api/v1/mirbase/comparar-guardados/", form);
      await refresh();
    } catch (err) {
      setError(err instanceof Error ? err.message : "No se pudo iniciar la identificación.");
    } finally {
      setBusy(false);
    }
  }

  return (
    <div>
      <PageHeader title="Identificación de miRNAs" description="Comparación de las secuencias colapsadas contra mature.fa. La clasificación corre en el backend." />
      {!userId ? <EmptyState title="No hay análisis activo" detail="Carga los archivos antes de identificar miRNA." /> : null}
      {error ? <div className="mb-4"><ErrorState message={error} /></div> : null}
      <div className="mb-4 flex flex-wrap gap-3">
        <Button onClick={start} disabled={!userId || busy}>Identificar miRNAs</Button>
        {userId ? <a className="rounded-md border border-line px-4 py-2 text-sm" href={apiUrl(`/api/v1/mirbase/resultados/${userId}/csv`)}>Descargar CSV</a> : null}
      </div>
      {stats?.status === "cargando" ? <Spinner label={stats.progress_message || "Identificando miRNAs"} /> : null}
      {stats ? (
        <Panel className="mb-4">
          <dl className="grid gap-2 sm:grid-cols-2">
            <Stat label="Registros" value={formatNumber(stats.total_registros_analizados)} />
            <Stat label="Conocidos" value={formatNumber(stats.indicadores_clave?.total_conocidos)} />
            <Stat label="Novedosos" value={formatNumber(stats.indicadores_clave?.total_novedosos)} />
          </dl>
        </Panel>
      ) : null}
      <div className="mb-4 grid gap-3 sm:grid-cols-2">
        <input className="rounded-md border border-line px-3 py-2 text-sm" placeholder="Buscar id, especie o secuencia" value={query} onChange={(e) => setQuery(e.target.value)} />
        <select className="rounded-md border border-line px-3 py-2 text-sm" value={matchType} onChange={(e) => setMatchType(e.target.value)}>
          <option value="">Todas las clasificaciones</option>
          <option value="exact">exact</option>
          <option value="seed">seed</option>
          <option value="full_alignment">full_alignment</option>
          <option value="ambiguous">ambiguous</option>
          <option value="novel">novel</option>
        </select>
      </div>
      <p className="mb-2 text-sm text-muted">{total} resultados</p>
      <div className="overflow-x-auto rounded-lg border border-line bg-surface">
        <table className="min-w-full text-left text-sm">
          <thead className="border-b border-line text-muted">
            <tr>
              <th className="px-3 py-2">miRNA</th>
              <th className="px-3 py-2">miRBase</th>
              <th className="px-3 py-2">Especie</th>
              <th className="px-3 py-2">Tipo</th>
              <th className="px-3 py-2">Lecturas</th>
              <th className="px-3 py-2">Secuencia</th>
            </tr>
          </thead>
          <tbody>
            {rows.map((row) => (
              <tr key={row.id} className="border-b border-line last:border-0">
                <td className="px-3 py-2">{row.mirna_id || "No disponible"}</td>
                <td className="px-3 py-2">{row.mirbase_id || "No disponible"}</td>
                <td className="px-3 py-2">{row.species || "No disponible"}</td>
                <td className="px-3 py-2">{row.match_type || "No disponible"}</td>
                <td className="px-3 py-2">{formatNumber(row.read_count)}</td>
                <td className="px-3 py-2 font-mono text-xs">{row.sequence || "No disponible"}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </div>
  );
}
