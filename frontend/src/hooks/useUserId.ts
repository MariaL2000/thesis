"use client";

import { useEffect, useState } from "react";
import { readUserId } from "@/lib/session";

export function useUserId() {
  const [userId, setUserId] = useState<number | null>(null);
  const [ready, setReady] = useState(false);

  useEffect(() => {
    const sync = () => setUserId(readUserId());
    sync();
    setReady(true);
    window.addEventListener("mirna-user-changed", sync);
    window.addEventListener("storage", sync);
    return () => {
      window.removeEventListener("mirna-user-changed", sync);
      window.removeEventListener("storage", sync);
    };
  }, []);

  return { userId, ready };
}
