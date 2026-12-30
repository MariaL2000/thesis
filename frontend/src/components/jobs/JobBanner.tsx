"use client";

import { useCallback, useState } from "react";
import { ProgressBar, Spinner } from "@/components/ui/Primitives";
import { usePolling } from "@/hooks/usePolling";
import { useUserId } from "@/hooks/useUserId";
import { apiGet } from "@/lib/api";
import { anyProcessing, jobLabel, mapJobState } from "@/lib/jobs";
import type { PipelineJob } from "@/lib/types";

export function JobBanner() {
  const { userId } = useUserId();
  const [jobs, setJobs] = useState<PipelineJob[]>([]);

  const refresh = useCallback(async () => {
    if (!userId) {
      setJobs([]);
      return;
    }
    try {
      const payload = await apiGet<{ jobs: PipelineJob[] }>(`/api/v1/jobs/${userId}`);
      setJobs(payload.jobs);
    } catch {
      setJobs([]);
    }
  }, [userId]);

  usePolling(Boolean(userId), refresh, 2500);

  const active = jobs.filter((job) => mapJobState(job.estado) === "processing");
  if (!userId || active.length === 0) return null;

  return (
    <div className="border-b border-line bg-sage-soft px-4 py-3 sm:px-8">
      <div className="flex flex-col gap-3">
        {active.map((job) => (
          <div key={`${job.tipo}-${job.archivo}`}>
            <Spinner label={jobLabel(job)} />
            {typeof job.progress_pct === "number" ? (
              <div className="mt-2">
                <ProgressBar value={job.progress_pct} />
                <p className="mt-1 text-xs text-muted">{Math.round(job.progress_pct)}%</p>
              </div>
            ) : null}
          </div>
        ))}
        {anyProcessing(jobs) ? (
          <p className="text-xs text-muted">Puedes seguir navegando mientras el backend termina estas tareas.</p>
        ) : null}
      </div>
    </div>
  );
}
