export function formatMetric(value: number | null | undefined, digits = 3): string {
  if (value === null || value === undefined || Number.isNaN(value)) return "No disponible";
  return value.toFixed(digits);
}

export function formatNumber(value: number | null | undefined): string {
  if (value === null || value === undefined || Number.isNaN(value)) return "No disponible";
  return new Intl.NumberFormat("es").format(value);
}

export function formatBytes(value: number): string {
  if (value < 1024) return `${value} B`;
  if (value < 1024 * 1024) return `${(value / 1024).toFixed(1)} KB`;
  return `${(value / (1024 * 1024)).toFixed(1)} MB`;
}

const ALLOWED = [".fastq.gz", ".fasta.gz", ".fa.gz", ".fq.gz", ".fastq", ".fasta", ".fa", ".fq"];

export function validateSequenceFile(file: File | null, label: string): string | null {
  if (!file) return `${label} es obligatorio.`;
  const name = file.name.toLowerCase();
  if (!ALLOWED.some((suffix) => name.endsWith(suffix))) {
    return `${label}: formato no admitido. Usa FASTA, FASTQ o sus versiones comprimidas.`;
  }
  if (file.size <= 0) return `${label}: el archivo está vacío.`;
  if (file.size > 1024 * 1024 * 1024) return `${label}: supera el límite de 1 GB.`;
  return null;
}
