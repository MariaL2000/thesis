from sqlalchemy import create_engine
from sqlalchemy.orm import declarative_base, sessionmaker

DATABASE_URL = "sqlite:///./analisis_bio.db"

engine = create_engine(
    DATABASE_URL,
    connect_args={"check_same_thread": False, "timeout": 30},
)


from sqlalchemy import event


@event.listens_for(engine, "connect")
def _sqlite_wal(dbapi_conn, _connection_record):
    if DATABASE_URL.startswith("sqlite"):
        cursor = dbapi_conn.cursor()
        cursor.execute("PRAGMA journal_mode=WAL")
        cursor.execute("PRAGMA busy_timeout=30000")
        cursor.close()
SessionLocal = sessionmaker(autocommit=False, autoflush=False, bind=engine)
Base = declarative_base()


def ensure_sqlite_columns():
    """create_all no agrega columnas nuevas en SQLite ya existente."""
    if not DATABASE_URL.startswith("sqlite"):
        return
    with engine.begin() as conn:
        rows = conn.exec_driver_sql("PRAGMA table_info(pipeline_job_status)").fetchall()
        if not rows:
            return
        existing = {row[1] for row in rows}
        if "progress_pct" not in existing:
            conn.exec_driver_sql(
                "ALTER TABLE pipeline_job_status ADD COLUMN progress_pct FLOAT DEFAULT 0"
            )
        if "progress_message" not in existing:
            conn.exec_driver_sql(
                "ALTER TABLE pipeline_job_status ADD COLUMN progress_message VARCHAR(255)"
            )


def get_db():
  db = SessionLocal()
  try:
    yield db
  finally:
    db.close()