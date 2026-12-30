const API_URL = process.env.NEXT_PUBLIC_API_URL ?? "http://127.0.0.1:8000";

export class ApiError extends Error {
  status: number;
  payload: unknown;

  constructor(message: string, status: number, payload: unknown) {
    super(message);
    this.status = status;
    this.payload = payload;
  }
}

function detailMessage(payload: unknown, fallback: string): string {
  if (!payload || typeof payload !== "object") return fallback;
  const detail = (payload as { detail?: unknown; mensaje?: unknown }).detail;
  if (typeof detail === "string") return detail;
  if (detail && typeof detail === "object" && "mensaje" in detail) {
    return String((detail as { mensaje: unknown }).mensaje);
  }
  const mensaje = (payload as { mensaje?: unknown }).mensaje;
  if (typeof mensaje === "string") return mensaje;
  return fallback;
}

export async function apiGet<T>(path: string): Promise<T> {
  const response = await fetch(`${API_URL}${path}`, { cache: "no-store" });
  const payload = await response.json().catch(() => null);
  if (!response.ok) {
    throw new ApiError(detailMessage(payload, `Error ${response.status}`), response.status, payload);
  }
  return payload as T;
}

export async function apiPostForm<T>(path: string, form: FormData): Promise<T> {
  const response = await fetch(`${API_URL}${path}`, { method: "POST", body: form });
  const payload = await response.json().catch(() => null);
  if (!response.ok) {
    throw new ApiError(detailMessage(payload, `Error ${response.status}`), response.status, payload);
  }
  return payload as T;
}

export async function apiPost<T>(path: string): Promise<T> {
  const response = await fetch(`${API_URL}${path}`, { method: "POST" });
  const payload = await response.json().catch(() => null);
  if (!response.ok) {
    throw new ApiError(detailMessage(payload, `Error ${response.status}`), response.status, payload);
  }
  return payload as T;
}

export function apiUrl(path: string): string {
  return `${API_URL}${path}`;
}

export function plotUrl(path: string): string {
  return `${API_URL}${path}`;
}

export { API_URL };
