from django.urls import path
from . import views

path("pairwise/", views.pairwise_compare_view, name="pairwise_compare"),

# Повний список має виглядати приблизно так:
urlpatterns = [
    path("", views.home, name="home"),
    path("about/", views.about, name="about"),
    path("fasta-viewer/", views.fasta_viewer, name="fasta_viewer"),
    path("assemble/", views.assemble, name="assemble"),
    path("compare/", views.compare, name="compare"),
    path("pairwise/", views.pairwise_compare_view, name="pairwise_compare"),  # ← новий
    path("alignment-viewer/", views.alignment_viewer, name="alignment_viewer"),

    # API
    path("api/assemble/start/", views.assemble_start, name="assemble_start"),
    path("api/assemble/status/", views.assemble_status, name="assemble_status"),
    path("api/assemble/result/", views.assemble_result, name="assemble_result"),
    path("api/compare/start/", views.compare_start, name="compare_start"),
    path("api/compare/status/", views.compare_status, name="compare_status"),
    path("api/reference-assembly/start/", views.reference_assembly_start, name="reference_assembly_start"),
    path("api/reference-assembly/status/", views.reference_assembly_status, name="reference_assembly_status"),
    path("api/alignment/chunk/", views.alignment_chunk, name="alignment_chunk"),
    path("api/alignment/diff-index/", views.alignment_diff_index, name="alignment_diff_index"),
]
