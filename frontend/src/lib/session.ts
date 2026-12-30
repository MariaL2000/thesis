const KEY = "mirna-pipeline-user-id";

export function readUserId(): number | null {
  if (typeof window === "undefined") return null;
  const raw = window.localStorage.getItem(KEY);
  if (!raw) return null;
  const value = Number(raw);
  return Number.isFinite(value) && value > 0 ? value : null;
}

export function writeUserId(userId: number) {
  window.localStorage.setItem(KEY, String(userId));
  window.dispatchEvent(new Event("mirna-user-changed"));
}

export function clearUserId() {
  window.localStorage.removeItem(KEY);
  window.dispatchEvent(new Event("mirna-user-changed"));
}
