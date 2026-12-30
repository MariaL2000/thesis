"use client";

import { FormEvent, useState } from "react";
import { Button, ErrorState, PageHeader, Panel, Spinner } from "@/components/ui/Primitives";
import { apiPostForm } from "@/lib/api";
import { formatBytes, validateSequenceFile } from "@/lib/format";
import { writeUserId } from "@/lib/session";
import { useUserId } from "@/hooks/useUserId";

export default function UploadPage() {
  const { userId } = useUserId();
  const [mirna, setMirna] = useState<File | null>(null);
  const [transcriptome, setTranscriptome] = useState<File | null>(null);
  const [minLen, setMinLen] = useState(18);
  const [maxLen, setMaxLen] = useState(25);
  const [error, setError] = useState<string | null>(null);
  const [message, setMessage] = useState<string | null>(null);
  const [busy, setBusy] = useState(false);

  async function onSubmit(event: FormEvent) {
    event.preventDefault();
    const mirnaError = validateSequenceFile(mirna, "Small RNA-seq");
    const transcriptomeError = validateSequenceFile(transcriptome, "Transcriptoma");
    if (mirnaError || transcriptomeError) {
      setError(mirnaError || transcriptomeError);
      return;
    }
    if (minLen < 16 || maxLen > 30 || minLen > maxLen) {
      setError("El rango de longitud del miRNA debe estar entre 16 y 30, con mínimo menor o igual al máximo.");
      return;
    }
    setBusy(true);
    setError(null);
    setMessage(null);
    try {
      const form = new FormData();
      form.set("user_id", String(userId ?? 0));
      form.set("min_len_mirna", String(minLen));
      form.set("max_len_mirna", String(maxLen));
      form.set("mirna_file", mirna as File);
      form.set("transcriptome_file", transcriptome as File);
      const payload = await apiPostForm<{ user_id: number; message: string }>("/api/v1/upload-inputs/", form);
      writeUserId(payload.user_id);
      setMessage(payload.message);
    } catch (err) {
      setError(err instanceof Error ? err.message : "No se pudo subir los archivos.");
    } finally {
      setBusy(false);
    }
  }

  return (
    <div>
      <PageHeader
        title="Carga de datos"
        description="Los dos archivos son obligatorios. El backend acepta FASTA, FASTQ y esas extensiones comprimidas, hasta 1 GB cada uno. El procesamiento ocurre en el servidor."
      />
      <Panel>
        <form className="space-y-5" onSubmit={onSubmit}>
          <FileField label="Small RNA-seq / miRNA" file={mirna} onChange={setMirna} />
          <FileField label="Transcriptoma / mRNA" file={transcriptome} onChange={setTranscriptome} />
          <div className="grid gap-4 sm:grid-cols-2">
            <label className="text-sm">
              Longitud mínima del miRNA
              <input className="mt-1 w-full rounded-md border border-line px-3 py-2" type="number" value={minLen} onChange={(e) => setMinLen(Number(e.target.value))} />
            </label>
            <label className="text-sm">
              Longitud máxima del miRNA
              <input className="mt-1 w-full rounded-md border border-line px-3 py-2" type="number" value={maxLen} onChange={(e) => setMaxLen(Number(e.target.value))} />
            </label>
          </div>
          <p className="text-sm text-muted">Por defecto 18–25 nt. En plantas puede ampliarse hasta 30 nt.</p>
          {error ? <ErrorState message={error} /> : null}
          {message ? <p className="text-sm text-sage-dark">{message}</p> : null}
          {busy ? <Spinner label="Enviando archivos al backend" /> : null}
          <Button type="submit" disabled={busy}>Subir y procesar</Button>
        </form>
      </Panel>
    </div>
  );
}

function FileField({ label, file, onChange }: { label: string; file: File | null; onChange: (file: File | null) => void }) {
  return (
    <label className="block text-sm">
      {label}
      <input
        className="mt-1 block w-full text-sm"
        type="file"
        accept=".fa,.fasta,.fq,.fastq,.fa.gz,.fasta.gz,.fq.gz,.fastq.gz"
        onChange={(event) => onChange(event.target.files?.[0] ?? null)}
      />
      {file ? <span className="mt-1 block text-muted">{file.name} · {formatBytes(file.size)}</span> : null}
    </label>
  );
}
