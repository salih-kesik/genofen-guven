-- GENOFEN-GÜVEN V22.0 Veritabanı Migration Dosyası
-- 1. Gerçek deneysel veriler ve sentetik demo verileri ayrı tablolarda tutulur.
-- 2. Birincil anahtarlar, benzersizlik kısıtları (unique_hash) ve yabancı anahtarlar tanımlanır.
-- 3. Eğitim/validasyon/test veri ayrımları, model sürüm geçmişi ve işlem kayıtları (audit_logs) saklanır.

CREATE TABLE IF NOT EXISTS public.model_versions (
    id BIGSERIAL PRIMARY KEY,
    model_surumu TEXT UNIQUE NOT NULL,
    egitim_tarihi TIMESTAMPTZ NOT NULL DEFAULT NOW(),
    ozellikler JSONB NOT NULL,
    katsayilar JSONB NOT NULL,
    validasyon_esigi DOUBLE PRECISION NOT NULL,
    egitim_protein_sayisi INTEGER NOT NULL,
    model_lisansi TEXT NOT NULL,
    sinirlamalar TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS public.experimental_variants (
    id BIGSERIAL PRIMARY KEY,
    kayit_id TEXT NOT NULL,
    unique_hash TEXT UNIQUE NOT NULL,
    veri_turu TEXT NOT NULL CHECK (veri_turu = 'GERCEK_DENEYSEL'),
    organizma TEXT NOT NULL,
    tax_id TEXT NOT NULL,
    gen_adi TEXT NOT NULL,
    protein_adi TEXT,
    uniprot_acc TEXT NOT NULL,
    accession TEXT,
    pdb_kodu TEXT,
    pdb_zincir TEXT DEFAULT 'A',
    pozisyon INTEGER NOT NULL CHECK (pozisyon > 0),
    degisim TEXT NOT NULL,
    referans_dizi TEXT,
    deney_turu TEXT,
    deneysel_olcum DOUBLE PRECISION,
    olcum_birimi TEXT,
    deney_kosullari TEXT,
    etiket INTEGER CHECK (etiket IN (0, 1)),
    kaynak_id TEXT NOT NULL,
    kaynak_baglantisi TEXT,
    veri_kalitesi TEXT DEFAULT 'DOGRULANDI',
    veri_kullanim_kosullari TEXT DEFAULT 'Akademik Araştırma',
    olusturulma_zamani TIMESTAMPTZ NOT NULL DEFAULT NOW()
);

CREATE TABLE IF NOT EXISTS public.synthetic_demo_variants (
    id BIGSERIAL PRIMARY KEY,
    kayit_id TEXT NOT NULL,
    unique_hash TEXT UNIQUE NOT NULL,
    veri_turu TEXT NOT NULL CHECK (veri_turu = 'SENTETIK_DEMO'),
    organizma TEXT NOT NULL,
    tax_id TEXT NOT NULL,
    gen_adi TEXT NOT NULL,
    protein_adi TEXT,
    uniprot_acc TEXT NOT NULL,
    accession TEXT,
    pdb_kodu TEXT,
    pdb_zincir TEXT DEFAULT 'A',
    pozisyon INTEGER NOT NULL CHECK (pozisyon > 0),
    degisim TEXT NOT NULL,
    referans_dizi TEXT,
    deney_turu TEXT,
    deneysel_olcum DOUBLE PRECISION,
    olcum_birimi TEXT,
    deney_kosullari TEXT,
    etiket INTEGER CHECK (etiket IN (0, 1)),
    kaynak_id TEXT,
    kaynak_baglantisi TEXT,
    veri_kalitesi TEXT DEFAULT 'SENTETIK_DEMO',
    veri_kullanim_kosullari TEXT DEFAULT 'Yalnızca Yazılım Testi',
    olusturulma_zamani TIMESTAMPTZ NOT NULL DEFAULT NOW()
);

CREATE TABLE IF NOT EXISTS public.dataset_splits (
    id BIGSERIAL PRIMARY KEY,
    split_set_id TEXT NOT NULL,
    variant_hash TEXT NOT NULL REFERENCES public.experimental_variants(unique_hash) ON DELETE CASCADE,
    uniprot_acc TEXT NOT NULL,
    kume_tipi TEXT NOT NULL CHECK (kume_tipi IN ('TRAIN', 'VALIDATION', 'TEST')),
    olusturulma_zamani TIMESTAMPTZ NOT NULL DEFAULT NOW(),
    UNIQUE (split_set_id, variant_hash)
);

CREATE TABLE IF NOT EXISTS public.audit_logs (
    id BIGSERIAL PRIMARY KEY,
    islem_tipi TEXT NOT NULL,
    hedef_tablo TEXT NOT NULL,
    detay TEXT NOT NULL,
    olusturulma_zamani TIMESTAMPTZ NOT NULL DEFAULT NOW()
);

-- Row Level Security (RLS) Politikaları
ALTER TABLE public.experimental_variants ENABLE ROW LEVEL SECURITY;
ALTER TABLE public.synthetic_demo_variants ENABLE ROW LEVEL SECURITY;
ALTER TABLE public.model_versions ENABLE ROW LEVEL SECURITY;
ALTER TABLE public.dataset_splits ENABLE ROW LEVEL SECURITY;
ALTER TABLE public.audit_logs ENABLE ROW LEVEL SECURITY;

-- Genel okuma (anon) ve kontrollü ekleme politikaları
CREATE POLICY "public_read_exp" ON public.experimental_variants FOR SELECT USING (true);
CREATE POLICY "public_insert_exp" ON public.experimental_variants FOR INSERT WITH CHECK (veri_turu = 'GERCEK_DENEYSEL' AND kaynak_id IS NOT NULL);

CREATE POLICY "public_read_demo" ON public.synthetic_demo_variants FOR SELECT USING (true);
CREATE POLICY "public_insert_demo" ON public.synthetic_demo_variants FOR INSERT WITH CHECK (veri_turu = 'SENTETIK_DEMO');

CREATE POLICY "public_read_models" ON public.model_versions FOR SELECT USING (true);
CREATE POLICY "public_read_splits" ON public.dataset_splits FOR SELECT USING (true);
CREATE POLICY "public_insert_audit" ON public.audit_logs FOR INSERT WITH CHECK (true);
