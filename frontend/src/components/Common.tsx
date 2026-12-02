import { AlertCircle, LoaderCircle, RotateCw } from "lucide-react";

export function LoadingState({ label = "Loading database records…" }: { label?: string }) {
  return (
    <div className="state-card loading-state" role="status">
      <LoaderCircle className="spin" size={21} />
      <span>{label}</span>
    </div>
  );
}

export function ErrorState({
  message,
  onRetry,
}: {
  message: string;
  onRetry?: () => void;
}) {
  return (
    <div className="state-card error-state" role="alert">
      <AlertCircle size={20} />
      <div className="state-copy">
        <strong>Could not load these records</strong>
        <span>{message}</span>
      </div>
      {onRetry && (
        <button className="button button-secondary button-small" onClick={onRetry}>
          <RotateCw size={14} />
          Retry
        </button>
      )}
    </div>
  );
}

export function EmptyState({
  title,
  description,
}: {
  title: string;
  description: string;
}) {
  return (
    <div className="empty-state">
      <span className="empty-state-mark">
        <AlertCircle size={18} />
      </span>
      <strong>{title}</strong>
      <p>{description}</p>
    </div>
  );
}

export function Pagination({
  offset,
  limit,
  total,
  onPage,
}: {
  offset: number;
  limit: number;
  total: number;
  onPage: (offset: number) => void;
}) {
  const first = total === 0 ? 0 : offset + 1;
  const last = Math.min(offset + limit, total);
  return (
    <div className="pagination">
      <span>
        Showing <strong>{first.toLocaleString()}–{last.toLocaleString()}</strong> of{" "}
        <strong>{total.toLocaleString()}</strong>
      </span>
      <div className="pagination-actions">
        <button
          className="button button-secondary button-small"
          disabled={offset === 0}
          onClick={() => onPage(Math.max(0, offset - limit))}
          type="button"
        >
          Previous
        </button>
        <button
          className="button button-secondary button-small"
          disabled={offset + limit >= total}
          onClick={() => onPage(offset + limit)}
          type="button"
        >
          Next
        </button>
      </div>
    </div>
  );
}
