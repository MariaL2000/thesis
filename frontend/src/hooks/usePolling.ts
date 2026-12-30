"use client";

import { useEffect, useRef } from "react";

export function usePolling(enabled: boolean, callback: () => void | Promise<void>, intervalMs = 2500) {
  const saved = useRef(callback);
  saved.current = callback;

  useEffect(() => {
    if (!enabled) return;
    let cancelled = false;
    const tick = async () => {
      if (!cancelled) await saved.current();
    };
    tick();
    const id = window.setInterval(tick, intervalMs);
    return () => {
      cancelled = true;
      window.clearInterval(id);
    };
  }, [enabled, intervalMs]);
}
