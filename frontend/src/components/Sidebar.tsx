
import {
  Activity,
  Atom,
  Database,
  Dna,
  LayoutDashboard,
  Network,
  Search,
} from "lucide-react";
import type { Page } from "../types";

interface SidebarProps {
  page: Page;
  onNavigate: (page: Page) => void;
  connection: "checking" | "connected" | "offline";
}

const navigation: Array<{
  label: string;
  page: Page;
  icon: typeof LayoutDashboard;
}> = [
  { label: "Overview", page: "dashboard", icon: LayoutDashboard },
  { label: "Proteins", page: "proteins", icon: Dna },
  { label: "Domains", page: "domains", icon: Atom },
  { label: "Graph Explorer", page: "graph", icon: Network },
  { label: "Global search", page: "search", icon: Search },
];

export default function Sidebar({
  page,
  onNavigate,
  connection,
}: SidebarProps) {
  return (
    <aside className="sidebar">
      <a
        className="brand"
        href="#overview"
        onClick={(event) => {
          event.preventDefault();
          onNavigate("dashboard");
        }}
      >
        <span className="brand-mark">
          <Activity size={21} strokeWidth={2.2} />
        </span>
        <span>
          <strong>Protein Relationship Analyzer</strong>
          <small>DATABASE PLATFORM</small>
        </span>
      </a>

      <div className="sidebar-section-label">WORKSPACE</div>

      <nav className="primary-nav" aria-label="Main navigation">
        {navigation.map(({ label, page: target, icon: Icon }) => (
          <button
            aria-label={label}
            className={`nav-item${page === target ? " active" : ""}`}
            key={target}
            onClick={() => onNavigate(target)}
            type="button"
          >
            <Icon size={18} strokeWidth={1.8} />
            <span>{label}</span>
            {page === target && <span className="nav-active-mark" />}
          </button>
        ))}
      </nav>

      <div className="sidebar-bottom">
        <div className="sidebar-database-card">
          <span className="sidebar-card-icon">
            <Database size={16} />
          </span>
          <div>
            <strong>Supabase</strong>
            <span>
              {connection === "connected"
                ? "PostgreSQL connection"
                : connection === "offline"
                  ? "API unavailable"
                  : "Checking API…"}
            </span>
          </div>
          <span className={`status-dot ${connection}`} />
        </div>

        <div className="sidebar-project">CSDS 341 · FINAL PROJECT</div>
      </div>
    </aside>
  );
}
