FROM python:3.12-slim
WORKDIR /app
COPY eudeploy ./eudeploy
ENV PYTHONDONTWRITEBYTECODE=1
CMD ["python3", "-m", "unittest", "discover", "-s", "eudeploy", "-t", ".", "-v"]
