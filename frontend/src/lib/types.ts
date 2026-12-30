export type JobState = "pending" | "processing" | "completed" | "failed";

export type PipelineJob = {
  id?: number;
  archivo?: string | null;
  tipo?: string | null;
  estado?: string | null;
  total_leidos?: number | null;
  validos_guardados?: number | null;
  descartados?: number | null;
  error?: string | null;
  progress_pct?: number | null;
  progress_message?: string | null;
};

export type ValidationStatus = {
  status: string;
  user_id: number;
  mensaje?: string | null;
  validaciones?: Array<{
    role: string;
    filename: string;
    status: string;
    format_ok?: boolean | null;
    size_ok?: boolean | null;
    structure_ok?: boolean | null;
    looks_like_mirna?: boolean | null;
    total_records?: number | null;
    invalid_records?: number | null;
    avg_quality?: number | null;
    detail?: string | null;
  }>;
  jobs?: PipelineJob[];
  mirna_summary?: {
    archivo: string;
    total_reads: number;
    reads_after_qc: number;
    unique_sequences: number;
    discarded: number;
    min_len?: number | null;
    max_len?: number | null;
  } | null;
  transcriptome_summary?: {
    id: number;
    archivo: string;
    total_transcritos?: number | null;
    transcritos_validos?: number | null;
    longitud_minima_bp?: number | null;
    longitud_maxima_bp?: number | null;
    longitud_promedio_bp?: number | null;
  } | null;
  cutadapt?: Record<string, unknown> | null;
  next_steps?: string[];
  detail?: string;
};

export type MirnaStats = {
  status: string;
  user_id: number;
  mensaje?: string;
  progress_pct?: number | null;
  progress_message?: string | null;
  total_registros_analizados: number;
  indicadores_clave?: {
    total_conocidos?: number;
    porcentaje_conocidos?: number;
    total_novedosos?: number;
    porcentaje_novedosos?: number;
  };
  resumen_por_categoria?: Array<{ clasificacion: string; cantidad: number; porcentaje: number }>;
};

export type MirnaRow = {
  id: number;
  mirna_id: string | null;
  mirbase_id: string | null;
  sequence: string | null;
  species: string | null;
  read_count: number | null;
  match_type: string | null;
  mismatches: number | null;
  alignment_score: number | null;
  source_file: string | null;
};

export type InteractionStats = {
  status: string;
  user_id: number;
  transcriptome_id?: number;
  mensaje?: string;
  progress_pct?: number | null;
  progress_message?: string | null;
  resumen_estadistico?: {
    total_candidatos: number;
    synthetic_negatives: number;
    unlabeled: number;
    identified_mirnas: number;
  };
};

export type InteractionRow = {
  id: number;
  mirna_id: string;
  mrna_id: string;
  gene_id: string | null;
  seed_match: number;
  seed_position: number | null;
  complementarity: number;
  mismatches: number;
  delta_g: number | null;
  accessibility: number | null;
  mirna_expression: number | null;
  label: number | null;
  label_source: string;
  ml_probability: number | null;
  evidence: string | null;
  model_version: string | null;
  degradome_category: string | null;
};

export type ModelStatus = {
  status: string;
  available?: boolean;
  version?: string | null;
  model_name?: string | null;
  threshold?: number | null;
  features?: string[] | null;
  trained_at?: string | null;
  error?: string;
  metrics_summary?: Record<string, { f1?: number | null; average_precision?: number | null; roc_auc?: number | null }>;
  latest_metrics_file?: {
    version?: string;
    best_model?: string;
    threshold?: number;
    features?: string[];
    metrics?: Record<string, Record<string, number | string | Record<string, number> | null>>;
    label_provenance?: Record<string, unknown>;
  } | null;
};

export type MlMetrics = {
  status: string;
  user_id: number;
  mensaje?: string;
  offline_training?: ModelStatus["latest_metrics_file"];
  runs: Array<{
    model_version: string | null;
    model_name: string | null;
    accuracy: number | null;
    precision: number | null;
    recall: number | null;
    f1_score: number | null;
    roc_auc: number | null;
    pr_auc: number | null;
    trained_at: string | null;
    mode: string;
  }>;
};

export type PlotItem = {
  filename: string;
  url: string;
  bytes: number;
};
