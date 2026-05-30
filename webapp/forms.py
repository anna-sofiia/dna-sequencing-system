from django import forms


class FastaUploadForm(forms.Form):
    fasta_file = forms.FileField(
        label="Оберіть FASTA-файл",
        help_text="Підтримуються файли .fasta, .fa, .fna"
    )


class FastqAssemblyForm(forms.Form):
    fastq_file = forms.FileField(
        label="Оберіть FASTQ-файл",
        help_text="Підтримуються файли .fastq або .fq"
    )
    min_quality = forms.IntegerField(
        label="Мінімальна якість рідів",
        initial=20, min_value=0, max_value=40
    )
    k_value = forms.IntegerField(
        label="Параметр k для графу де Брюйна",
        initial=31, min_value=3, max_value=99
    )
    min_contig_length = forms.IntegerField(
        label="Мінімальна довжина контигу",
        initial=200, min_value=50, max_value=10000
    )
    use_reference = forms.BooleanField(
        label="Зібрати за референсним геномом",
        required=False,
        help_text="Опційно: отримати повну послідовність на основі референсу"
    )
    reference_source = forms.ChoiceField(
        label="Джерело референсу",
        choices=[
            ("file", "Завантажити FASTA файл"),
            ("ncbi", "Завантажити з NCBI за accession"),
        ],
        required=False,
        initial="file"
    )
    reference_file = forms.FileField(
        label="Референсний FASTA файл",
        required=False
    )
    ncbi_accession = forms.CharField(
        label="Accession номер NCBI",
        required=False,
        max_length=50,
        help_text="Наприклад: NC_000908.2"
    )
    ncbi_email = forms.EmailField(
        label="Ваш email (для NCBI API)",
        required=False,
        help_text="NCBI вимагає email для запитів"
    )


class CompareForm(forms.Form):
    # ── Референс ──────────────────────────────────────────────────
    reference_source = forms.ChoiceField(
        label="Джерело референсу",
        choices=[
            ("file", "Завантажити FASTA файл"),
            ("ncbi", "Завантажити з NCBI за accession"),
        ],
        initial="file",
        required=True,
    )
    reference_file = forms.FileField(
        label="Референсний FASTA файл",
        required=False,
        help_text="FASTA файл — еталонний геном або зібрана послідовність",
    )
    ncbi_accession = forms.CharField(
        label="Accession номер NCBI",
        required=False,
        max_length=50,
        help_text="Наприклад: NC_000908.2 або NZ_CP159789.1",
    )
    ncbi_email = forms.EmailField(
        label="Ваш email (для NCBI API)",
        required=False,
        help_text="NCBI вимагає email для запитів",
    )

    # ── Зразок ────────────────────────────────────────────────────
    query_file = forms.FileField(
        label="Друга послідовність для порівняння",
        help_text="FASTA файл — контиги або інший геном",
    )

    def clean(self):
        cleaned = super().clean()
        source = cleaned.get("reference_source", "file")

        if source == "file":
            if not cleaned.get("reference_file"):
                self.add_error("reference_file",
                               "Завантажте FASTA файл референсу.")
        elif source == "ncbi":
            if not cleaned.get("ncbi_accession"):
                self.add_error("ncbi_accession",
                               "Введіть accession номер.")
            if not cleaned.get("ncbi_email"):
                self.add_error("ncbi_email",
                               "Введіть email для NCBI API.")
        return cleaned