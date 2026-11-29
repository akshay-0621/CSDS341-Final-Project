
import os
from pathlib import Path
from dotenv import load_dotenv
from sqlalchemy import create_engine, text

# Locate backend/.env automatically
BASE_DIR = Path(__file__).resolve().parent.parent
ENV_PATH = BASE_DIR / ".env"

load_dotenv(ENV_PATH)

DATABASE_URL = os.getenv("DATABASE_URL")

if not DATABASE_URL:
    raise ValueError(
        f"DATABASE_URL is missing. Checked: {ENV_PATH}"
    )

# Create database engine
engine = create_engine(
    DATABASE_URL,
    pool_pre_ping=True
)


def test_connection():
    try:
        with engine.connect() as connection:
            result = connection.execute(text("SELECT 1"))
            print("Database connection successful!")
            print("Test result:", result.scalar())
            return True

    except Exception as e:
        print("Database connection failed!")
        print("Error:", e)
        return False
