import type { JobState, PipelineJob } from "@/lib/types";

export function mapJobState(estado?: string | null): JobState {
  const value = (estado ?? "").toLowerCase();
  if (value === "completado" || value === "completed") return "completed";
  if (value === "error" || value === "failed") return "failed";
  if (value === "procesando" || value === "processing" || value === "validando" || value === "cargando") {
    return "processing";
  }
  return "pending";
}

export function jobLabel(job: PipelineJob): string {
  if (job.progress_message) return job.progress_message;
  const state = mapJobState(job.estado);
  if (state === "processing") return "Procesando secuencias";
  if (state === "completed") return "Resultados disponibles";
  if (state === "failed") return job.error || "La tarea falló";
  return "Pendiente";
}

export function anyProcessing(jobs: PipelineJob[]): boolean {
  return jobs.some((job) => mapJobState(job.estado) === "processing");
}
