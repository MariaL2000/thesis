"use client";

import Link from "next/link";
import { usePathname } from "next/navigation";
import { useEffect, useState } from "react";
import { JobBanner } from "@/components/jobs/JobBanner";
import { useUserId } from "@/hooks/useUserId";

const NAV = [
  { href: "/", label: "Dashboard" },
  { href: "/carga", label: "Carga de datos" },
  { href: "/analisis", label: "Análisis" },
  { href: "/mirnas", label: "Identificación de miRNAs" },
  { href: "/interacciones", label: "Interacciones" },
  { href: "/ml", label: "Machine Learning" },
  { href: "/visualizaciones", label: "Visualizaciones" },
  { href: "/documentacion", label: "Documentación" },
  { href: "/about", label: "About" },
];

export function AppShell({ children }: { children: React.ReactNode }) {
  const pathname = usePathname();
  const [open, setOpen] = useState(false);
  const { userId } = useUserId();

  useEffect(() => {
    setOpen(false);
  }, [pathname]);

  return (
    <div className="min-h-screen lg:grid lg:grid-cols-[240px_1fr]">
      <header className="flex items-center justify-between border-b border-line bg-surface px-4 py-3 lg:hidden">
        <Link href="/" className="font-semibold text-sage-dark">
          Pipeline miRNA
        </Link>
        <button
          type="button"
          className="rounded-md border border-line px-3 py-1.5 text-sm"
          aria-expanded={open}
          aria-controls="mobile-nav"
          onClick={() => setOpen((value) => !value)}
        >
          Menú
        </button>
      </header>

      <aside
        id="mobile-nav"
        className={`${open ? "block" : "hidden"} border-b border-line bg-surface lg:block lg:min-h-screen lg:border-b-0 lg:border-r`}
      >
        <div className="hidden px-5 py-6 lg:block">
          <p className="text-xs uppercase tracking-[0.16em] text-leaf">Bioinformática</p>
          <p className="mt-1 text-lg font-semibold text-sage-dark">Pipeline miRNA</p>
          <p className="mt-2 text-sm text-muted">
            {userId ? `Análisis activo: usuario ${userId}` : "Sin análisis activo"}
          </p>
        </div>
        <nav aria-label="Secciones" className="px-3 py-3">
          <ul className="space-y-1">
            {NAV.map((item) => {
              const active = pathname === item.href;
              return (
                <li key={item.href}>
                  <Link
                    href={item.href}
                    className={`block rounded-md px-3 py-2 text-sm ${
                      active ? "bg-sage-soft font-medium text-sage-dark" : "text-ink hover:bg-paper"
                    }`}
                  >
                    {item.label}
                  </Link>
                </li>
              );
            })}
          </ul>
        </nav>
      </aside>

      <div className="min-w-0">
        <JobBanner />
        <main className="px-4 py-6 sm:px-8 sm:py-8">{children}</main>
      </div>
    </div>
  );
}
