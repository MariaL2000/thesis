"use client";

import { useCallback, useState } from "react";
import { EmptyState, ErrorState, PageHeader } from "@/components/ui/Primitives";
import { usePolling } from "@/hooks/usePolling";
import { useUserId } from "@/hooks/useUserId";
import { apiGet, plotUrl } from "@/lib/api";
import type { PlotItem } from "@/lib/types";

export default function VisualizationsPage() {
  const { userId } = useUserId();
  const [plots, setPlots] = useState<PlotItem[]>([]);
  const [error, setError] = useState<string | null>(null);

  const refresh = useCallback(async () => {
    if (!userId) return;
    try {
      const payload = await apiGet<{ plots: PlotItem[] }>(`/api/v1/visuals/${userId}`);
      setPlots(payload.plots);
      setError(null);
    } catch (err) {
      setError(err instanceof Error ? err.message : "No se pudieron listar los gráficos.");
    }
  }, [userId]);

  usePolling(Boolean(userId), refresh, 4000);

  return (
    <div>
      <PageHeader title="Visualizaciones" description="Figuras generadas por Matplotlib en el backend. Solo se muestran archivos que existen en disco." />
      {!userId ? <EmptyState title="No hay análisis activo" detail="Los gráficos aparecen después de la inferencia." /> : null}
      {error ? <ErrorState message={error} /> : null}
      {userId && plots.length === 0 ? <EmptyState title="Todavía no hay gráficos" detail="Ejecuta la inferencia de Machine Learning para generar las figuras." /> : null}
      <div className="mt-4 grid gap-4 lg:grid-cols-2">
        {plots.map((plot) => (
          <figure key={plot.filename} className="rounded-lg border border-line bg-surface p-3">
            {/* El backend sirve PNG/SVG estáticos; no se reescriben en el cliente. */}
            <img src={plotUrl(plot.url)} alt={plot.filename} className="h-auto w-full" />
            <figcaption className="mt-2 text-sm text-muted">{plot.filename}</figcaption>
          </figure>
        ))}
      </div>
    </div>
  );
}
