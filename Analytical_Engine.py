"""Exploratory analysis of a STRING network CSV."""
import argparse
from pathlib import Path

import pandas as pd

SCORE_COLUMNS = (
    "score", "nscore", "fscore", "pscore", "ascore", "escore", "dscore", "tscore",
)
REQUIRED_COLUMNS = ("preferredName_A", "preferredName_B", *SCORE_COLUMNS)


def load_interactions(source):
    """Read an edge table with normalized STRING scores; preserve missing scores."""
    frame = pd.read_csv(source)
    missing = set(REQUIRED_COLUMNS) - set(frame.columns)
    if missing:
        raise ValueError(f"Missing columns: {', '.join(sorted(missing))}")
    if frame.empty:
        raise ValueError("The edge table is empty.")
    if frame[["preferredName_A", "preferredName_B"]].isna().any().any():
        raise ValueError("Protein names cannot be missing.")
    for column in SCORE_COLUMNS:
        frame[column] = pd.to_numeric(frame[column], errors="raise")
        if not frame[column].dropna().between(0, 1).all():
            raise ValueError(f"{column} must be normalized to the 0–1 STRING score scale.")
    return frame


def filter_high_confidence(frame):
    """Original exploratory thresholds, inclusive and explicit."""
    return frame.loc[
        (frame["score"] >= 0.9)
        & (frame["escore"] >= 0.8)
        & (frame["dscore"] >= 0.7)
    ].copy()


def analyze(df, output_dir, show=False):
    """Produce summaries and charts without fetching external data."""
    import matplotlib
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import seaborn as sns
    import networkx as nx

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    plot_count = 0
    html_count = 0

    def save_plot():
        nonlocal plot_count
        plot_count += 1
        plt.savefig(output_dir / f"plot-{plot_count:02d}.png", dpi=160, bbox_inches="tight")
        if show:
            plt.show()
        plt.close()

    def save_html(figure):
        nonlocal html_count
        html_count += 1
        figure.write_html(str(output_dir / f"interactive-{html_count:02d}.html"))
        if show:
            figure.show()

    print(df.describe().to_string())
    print(df.isnull().sum())

    plt.figure(figsize=(15, 12))

    scores = ['score', 'escore', 'dscore', 'tscore', 'ascore']
    for i, col in enumerate(scores, 1):
        plt.subplot(3, 2, i)
        sns.histplot(df[col], bins=30, kde=df[col].nunique() > 1)
        plt.title(f'Distribution of {col}')
        if df[col].notna().any():
            plt.axvline(df[col].median(), color='r', linestyle='--')
    plt.tight_layout()
    save_plot()

    plt.figure(figsize=(12, 10))
    corr_matrix = df[['nscore', 'fscore', 'pscore', 'ascore', 'escore',
                     'dscore', 'tscore']].corr(method='spearman')

    sns.heatmap(corr_matrix, annot=True, cmap='coolwarm', fmt=".2f",
                annot_kws={"size": 8}, vmin=-1, vmax=1)
    plt.title("Spearman correlation between score channels")
    plt.xticks(rotation=45)
    plt.yticks(rotation=0)
    plt.tight_layout()
    save_plot()

    top_genes = pd.concat([df['preferredName_A'], df['preferredName_B']]).value_counts().head(20)

    plt.figure(figsize=(10, 6))
    top_genes.plot(kind='barh', color='teal')
    plt.title("Top 20 proteins by edge-row count")
    plt.xlabel("Number of endpoints")
    plt.gca().invert_yaxis()
    save_plot()

    high_confidence = filter_high_confidence(df)

    print(f"\nHigh-confidence associations: {len(high_confidence)}")
    print(f"Number of associations: {len(high_confidence)}")
    print(high_confidence[['preferredName_A', 'preferredName_B', 'score']].head(3))
    if not high_confidence.empty:
        G = nx.from_pandas_edgelist(high_confidence, source='preferredName_A', target='preferredName_B', edge_attr='score')
        if G.number_of_nodes():
            plt.figure(figsize=(20, 20))
            pos = nx.spring_layout(G, k=0.5, iterations=200, seed=42)

            nx.draw_networkx_nodes(
                G, pos,
                node_size=200,
                node_color='tomato',
                alpha=0.9
            )
            nx.draw_networkx_edges(
                G, pos,
                edge_color='darkblue',
                width=1.5,
                alpha=0.8
            )
            nx.draw_networkx_labels(
                G, pos,
                font_size=10,
                font_family='sans-serif',
                font_weight='bold'
            )

            plt.title("High-confidence association network")
            plt.axis('off')
            plt.tight_layout()
            save_plot()

    else:
        print("No edge passed the network thresholds")
    if not high_confidence.empty:
        plt.figure(figsize=(10, 8))
        scatter = sns.scatterplot(
            data=high_confidence,
            x='escore',
            y='dscore',
            hue='score',
            palette='viridis',
            size='score',
            sizes=(20, 200),
            alpha=0.6
        )

        norm = plt.Normalize(
            high_confidence['score'].min(),
            high_confidence['score'].max()
        )
        sm = plt.cm.ScalarMappable(cmap='viridis', norm=norm)
        sm.set_array([])

        plt.colorbar(sm, ax=scatter.axes, label='Combined Score')

        plt.title("Experimental and database scores")
        plt.xlabel("Experimental Score")
        plt.ylabel("Database Score")
        plt.grid(alpha=0.2)
        plt.tight_layout()
        save_plot()
    if not high_confidence.empty:
        import plotly.express as px

        fig = px.scatter(
            high_confidence,
            x='escore',
            y='dscore',
            color='score',
            hover_data=['preferredName_A', 'preferredName_B'],
            title="Experimental vs database scores (interactive)",
            labels={'escore': 'Experimental Score', 'dscore': 'Database Score'},
            color_continuous_scale='viridis'
        )
        fig.update_layout(width=1000, height=800)
        save_html(fig)

    if not high_confidence.empty:
        import plotly.graph_objects as go
        pos = nx.spring_layout(G, dim=3, seed=42)
        edge_trace = []
        for edge in G.edges():
            x0, y0, z0 = pos[edge[0]]
            x1, y1, z1 = pos[edge[1]]
            edge_trace.append(
                go.Scatter3d(
                    x=[x0, x1, None],
                    y=[y0, y1, None],
                    z=[z0, z1, None],
                    mode='lines',
                    line=dict(width=1, color='#888'),
                    hoverinfo='none'
                )
            )
        node_trace = go.Scatter3d(
            x=[pos[node][0] for node in G.nodes()],
            y=[pos[node][1] for node in G.nodes()],
            z=[pos[node][2] for node in G.nodes()],
            mode='markers+text',
            marker=dict(
                size=6,
                color=[pos[node][2] for node in G.nodes()],
                colorscale='Viridis',
                opacity=0.8
            ),
            text=list(G.nodes()),
            textposition="top center",
            hoverinfo='text'
        )

        fig = go.Figure(
            data=edge_trace + [node_trace],
            layout=go.Layout(
                scene=dict(
                    xaxis=dict(visible=False),
                    yaxis=dict(visible=False),
                    zaxis=dict(visible=False)
                ),
                margin=dict(t=20, b=20, l=20, r=20),
                showlegend=False,
                hovermode='closest'
            )
        )

        fig.update_layout(
            title='3D association network',
            width=1200,
            height=800
        )
        save_html(fig)
    aging_genes = {'TP53', 'SIRT1', 'SIRT6', 'FOXO3', 'MTOR', 'AKT1',
                  'IGF1R', 'TERT', 'CDKN2A', 'KLOTHO'}

    aging_interactions = df[
        df['preferredName_A'].isin(aging_genes) |
        df['preferredName_B'].isin(aging_genes)
    ]

    print(f"\nAssociations involving the original aging-gene panel: {len(aging_interactions)}")
    df = df.assign(experimental_evidence=df['escore'] + df['dscore'])
    top_exp = df.dropna(subset=['experimental_evidence']).nlargest(20, 'experimental_evidence')[['preferredName_A', 'preferredName_B', 'escore', 'dscore']]

    print("\nTop associations by experimental + database score (ranking heuristic):")
    print(top_exp.to_string(index=False))

    high_confidence.to_csv(output_dir / "high-confidence.csv", index=False)
    top_exp.to_csv(output_dir / "score-ranking.csv", index=False)
    print(f"Outputs: {output_dir}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("protein_interactions.csv"),
                        help="STRING edge CSV (default: protein_interactions.csv)")
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    parser.add_argument("--show", action="store_true", help="Also open interactive plots")
    args = parser.parse_args(argv)
    try:
        frame = load_interactions(args.input)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    analyze(frame, args.output_dir, args.show)


if __name__ == "__main__":
    main()
