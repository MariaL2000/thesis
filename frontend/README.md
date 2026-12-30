# Frontend del pipeline miRNA

Interfaz Next.js para la API FastAPI del proyecto.

```powershell
# Backend, desde la raíz del repositorio
python -m uvicorn app.main:app --reload

# Frontend
cd frontend
bun install
bun run dev
```

La API se lee de `NEXT_PUBLIC_API_URL` (por defecto `http://127.0.0.1:8000`).
Abre la interfaz en `http://127.0.0.1:3000` o `http://localhost:3000`.
