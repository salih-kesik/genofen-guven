import io
import json
import os
import urllib.request
from datetime import datetime
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pdfplumber
import py3Dmol
import streamlit as st
import streamlit.components.v1 as components
from Bio import Entrez
from fpdf import FPDF
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    confusion_matrix,
    f1_score,
    precision_score,
    recall_score,
    roc_auc_score,
    roc_curve,
)
from supabase import create_client

Entrez.email = "genofen.arastirma@ornek.edu.tr"
CACHE_DOSYASI = "ncbi_cache.json"
KATALOG_DOSYASI = "genofen_v2026_katalog.csv"

st.set_page_config(page_title="GENOFEN-GÜVEN Simülasyonu", layout="wide")


# --- SUPABASE BULUT VERİTABANI BAĞLANTISI ---
@st.cache_resource
def supabase_baglan():
    try:
        url = st.secrets["SUPABASE_URL"]
        key = st.secrets["SUPABASE_KEY"]
        return create_client(url, key)
    except Exception:
        return None


supabase = supabase_baglan()

st.title("🧬 GENOFEN-GÜVEN: Mutasyon Tahmin Güvenilirlik & 3D Analiz Platformu")
st.write(
    "GENOFEN V20.26 yerel takson/genom kataloğu, canlı NCBI kanıt kapıları, "
    "3D yapısal gömülülük analizi ve bulut veritabanı senkronizasyonu ile çalışan araştırma platformu."
)

# --- 20 STANDART AMİNO ASİT BİYOKİMYA SÖZLÜĞÜ ---
AMINO_ASITLER = {
    "A": ("Alanin", "Apolar (Hidrofobik)", "Nötr", 89),
    "R": ("Arjinin", "Polar (Hidrofilik)", "Pozitif (+)", 174),
    "N": ("Asparajin", "Polar (Hidrofilik)", "Nötr", 132),
    "D": ("Aspartat", "Polar (Hidrofilik)", "Negatif (-)", 133),
    "C": ("Sistein", "Polar (Özel)", "Nötr", 121),
    "E": ("Glutamat", "Polar (Hidrofilik)", "Negatif (-)", 147),
    "Q": ("Glutamin", "Polar (Hidrofilik)", "Nötr", 146),
    "G": ("Glisin", "Apolar (Özel)", "Nötr", 75),
    "H": ("Histidin", "Polar (Hidrofilik)", "Pozitif (+)", 155),
    "I": ("İzolösin", "Apolar (Hidrofobik)", "Nötr", 131),
    "L": ("Lösin", "Apolar (Hidrofobik)", "Nötr", 131),
    "K": ("Lizin", "Polar (Hidrofilik)", "Pozitif (+)", 146),
    "M": ("Metiyonin", "Apolar (Hidrofobik)", "Nötr", 149),
    "F": ("Fenilalanin", "Apolar (Aromatik)", "Nötr", 165),
    "P": ("Prolin", "Apolar (Özel)", "Nötr", 115),
    "S": ("Serin", "Polar (Hidrofilik)", "Nötr", 105),
    "T": ("Treonin", "Polar (Hidrofilik)", "Nötr", 119),
    "W": ("Triptofan", "Apolar (Aromatik)", "Nötr", 204),
    "Y": ("Tirozin", "Polar (Aromatik)", "Nötr", 181),
    "V": ("Valin", "Apolar (Hidrofobik)", "Nötr", 117),
}


def amino_asit_analiz(degisim_kodu):
    kod = str(degisim_kodu).strip().upper()
    if len(kod) < 3 or kod[0] not in AMINO_ASITLER or kod[-1] not in AMINO_ASITLER:
        return "Geçersiz mutasyon kodu", "Bilinmiyor", 0.5
    eski_aa = AMINO_ASITLER[kod[0]]
    yeni_aa = AMINO_ASITLER[kod[-1]]
    boyut_farki = abs(yeni_aa[3] - eski_aa[3])

    if eski_aa[2] != yeni_aa[2] and "Nötr" not in (eski_aa[2], yeni_aa[2]):
        risk, skor = "⚠️ Yüksek Biyokimyasal Değişim (Zıt Yük)", 0.3
    elif eski_aa[1].split()[0] != yeni_aa[1].split()[0] or boyut_farki > 50:
        risk, skor = "🟡 Orta Biyokimyasal Değişim", 0.65
    else:
        risk, skor = "🟢 Konservatif Değişim", 1.0

    ozet = f"**{eski_aa[0]} ({kod[0]}) ➔ {yeni_aa[0]} ({kod[-1]})** | Yük: {eski_aa[2]} ➔ {yeni_aa[2]} | Kütle Farkı: {boyut_farki} Da"
    return ozet, risk, skor


# --- TÜRKÇE KARAKTER DÖNÜŞÜMÜ (STANDART PDF FONT UYUMU İÇİN) ---
def tr_temizle(metin):
    harita = str.maketrans("çğıöşüÇĞİÖŞÜ➔⚠️🟡🟢🔴🟠", "cgiosuCGIOSU->     ")
    return str(metin).translate(harita).encode("latin-1", "ignore").decode("latin-1").strip()


# --- BİLİMSEL PDF RAPORU OLUŞTURMA ---
def bilimsel_pdf_olustur(df_rapor, optimal_esik, katsayilar, metrikler_df, mcnemar_notu):
    pdf = FPDF(orientation="L", unit="mm", format="A4")
    pdf.set_auto_page_break(auto=True, margin=12)
    pdf.add_page()

    # Başlık Bandı
    pdf.set_fill_color(15, 23, 42)
    pdf.rect(0, 0, 297, 24, "F")
    pdf.set_text_color(255, 255, 255)
    pdf.set_font("Helvetica", "B", 15)
    pdf.set_xy(10, 6)
    pdf.cell(0, 6, tr_temizle("GENOFEN-GUVEN: Mutasyon Tahmin Guvenilirlik & Kalibrasyon Raporu"), ln=True)
    pdf.set_font("Helvetica", "", 9)
    pdf.set_x(10)
    tarih_str = datetime.now().strftime("%d.%m.%Y %H:%M")
    pdf.cell(0, 5, tr_temizle(f"TUBITAK 2204-A Arastirma Platformu | Rapor Tarihi: {tarih_str} | Toplam Kayit: {len(df_rapor)}"), ln=True)

    pdf.ln(8)
    pdf.set_text_color(15, 23, 42)

    # Bölüm 1: Kalibrasyon ve İstatistik Özeti
    pdf.set_font("Helvetica", "B", 11)
    pdf.cell(0, 7, tr_temizle("1. Lojistik Regresyon Kalibrasyonu & Istatistiksel Karsilastirma"), ln=True)
    pdf.set_font("Helvetica", "", 9)
    pdf.cell(0, 5, tr_temizle(f"ROC Youden Optimal Esik Degeri: {optimal_esik} | Ogrenilen Model Agirliklari: {katsayilar}"), ln=True)
    if mcnemar_notu:
        pdf.cell(0, 5, tr_temizle(mcnemar_notu), ln=True)
    pdf.ln(2)

    # Metrik Tablosu
    m_cols = ["Yontem", "TP", "FP (Hatali Onay)", "TN", "FN", "Precision", "Recall", "F1-Skoru"]
    m_widths = [75, 20, 35, 20, 20, 28, 28, 28]
    pdf.set_fill_color(226, 232, 240)
    pdf.set_font("Helvetica", "B", 9)
    for col, w in zip(m_cols, m_widths):
        pdf.cell(w, 7, tr_temizle(col), border=1, align="C", fill=True)
    pdf.ln()

    pdf.set_font("Helvetica", "", 9)
    for _, r in metrikler_df.iterrows():
        vals = [r["Yöntem"], r["TP"], r["FP (Hatalı Onay)"], r["TN"], r["FN"], r["Precision"], r["Recall"], r["F1-Skoru"]]
        for val, w in zip(vals, m_widths):
            pdf.cell(w, 6, tr_temizle(val), border=1, align="C")
        pdf.ln()

    pdf.ln(6)

    # Bölüm 2: Aday Mutasyon Değerlendirme Tablosu
    pdf.set_font("Helvetica", "B", 11)
    pdf.cell(0, 7, tr_temizle("2. Aday Mutasyon Guvenilirlik ve Kanit Kapisi Sonuclari"), ln=True)

    t_cols = ["Aday ID", "Canli (TaxId)", "PDB", "Degisim", "YZ Skor", "GENOFEN Skor", "Haric", "Degerlendirme Sonucu"]
    t_widths = [28, 56, 16, 22, 20, 28, 24, 83]
    pdf.set_fill_color(15, 23, 42)
    pdf.set_text_color(255, 255, 255)
    pdf.set_font("Helvetica", "B", 8)
    for col, w in zip(t_cols, t_widths):
        pdf.cell(w, 7, tr_temizle(col), border=1, align="C", fill=True)
    pdf.ln()

    pdf.set_text_color(15, 23, 42)
    pdf.set_font("Helvetica", "", 8)
    for idx, r in df_rapor.iterrows():
        fill = idx % 2 == 1
        pdf.set_fill_color(248, 250, 252)
        satir_vals = [
            str(r["Aday ID"])[:14],
            str(r["Canlı (TaxId)"])[:30],
            str(r["PDB Kodu"])[:6],
            str(r["Değişim"])[:10],
            str(r["YZ Tahmin Skoru"]),
            str(r["GENOFEN-GÜVEN Skoru"]),
            str(r["Hariç Tutma"])[:12],
            str(r["Değerlendirme Sonucu"])[:44],
        ]
        for val, w in zip(satir_vals, t_widths):
            pdf.cell(w, 6, tr_temizle(val), border=1, align="C", fill=fill)
        pdf.ln()

    return bytes(pdf.output())


# --- PDF DOSYASINDAN TABLO OKUMA ---
def pdf_tablo_oku(yuklenen_pdf):
    tum_satirlar = []
    basliklar = None
    with pdfplumber.open(yuklenen_pdf) as pdf:
        for sayfa in pdf.pages:
            tablolar = sayfa.extract_tables()
            for tablo in tablolar:
                for satir in tablo:
                    temiz = [h.replace("\n", " ").strip() if h else "" for h in satir]
                    if not any(temiz):
                        continue
                    if basliklar is None and ("Aday ID" in temiz or "Değişim" in temiz):
                        basliklar = temiz
                    elif basliklar is not None and len(temiz) == len(basliklar) and temiz[0] != basliklar[0]:
                        tum_satirlar.append(temiz)
    if basliklar and tum_satirlar:
        df_pdf = pd.DataFrame(tum_satirlar, columns=basliklar)
        for bool_col in ["Kapı 1 (TaxId)", "Kapı 2 (Accession)"]:
            if bool_col in df_pdf.columns:
                df_pdf[bool_col] = df_pdf[bool_col].astype(str).str.upper().isin(["TRUE", "1", "EVET", "GECTI"])
        for num_col in ["Pozisyon", "MSA Derinliği", "Gerçek Deney Sonucu"]:
            if num_col in df_pdf.columns:
                df_pdf[num_col] = pd.to_numeric(df_pdf[num_col], errors="coerce").fillna(0).astype(int)
        if "YZ Tahmin Skoru" in df_pdf.columns:
            df_pdf["YZ Tahmin Skoru"] = pd.to_numeric(df_pdf["YZ Tahmin Skoru"], errors="coerce").fillna(0.5)
        return df_pdf
    return None


# --- KATMAN 1: YEREL GENOFEN V20.26 KATALOĞU ---
def yerel_katalog_yukle():
    if not os.path.exists(KATALOG_DOSYASI):
        varsayilan_katalog = pd.DataFrame([
            {"tax_id": "562", "scientific_name": "Escherichia coli", "rank": "species", "tax_status": "active", "accession": "GCF_000005845.2", "excl_flag": "YOK"},
            {"tax_id": "1423", "scientific_name": "Bacillus subtilis", "rank": "species", "tax_status": "active", "accession": "GCF_000009045.1", "excl_flag": "YOK"},
            {"tax_id": "4932", "scientific_name": "Saccharomyces cerevisiae", "rank": "species", "tax_status": "active", "accession": "GCF_000146045.2", "excl_flag": "YOK"},
            {"tax_id": "6100", "scientific_name": "Aequorea victoria", "rank": "species", "tax_status": "active", "accession": "GCA_000710305.1", "excl_flag": "YOK"},
            {"tax_id": "11223", "scientific_name": "Eski Takson Kaydı", "rank": "no rank", "tax_status": "deleted", "accession": "GCA_000111222.1", "excl_flag": "SUPPRESSED"},
            {"tax_id": "99991", "scientific_name": "Bilinmeyen Metagenom", "rank": "clade", "tax_status": "merged", "accession": "GCA_900541235.1", "excl_flag": "MAG"},
        ])
        varsayilan_katalog.to_csv(KATALOG_DOSYASI, index=False)
    return pd.read_csv(KATALOG_DOSYASI, dtype=str)


def cache_yukle():
    if os.path.exists(CACHE_DOSYASI):
        try:
            with open(CACHE_DOSYASI, "r", encoding="utf-8") as f:
                return json.load(f)
        except Exception:
            return {}
    return {}


def cache_kaydet(veri):
    with open(CACHE_DOSYASI, "w", encoding="utf-8") as f:
        json.dump(veri, f, ensure_ascii=False, indent=2)


def hibrit_ncbi_sorgula(tax_id, accession):
    girilen_tax = str(tax_id).strip()
    girilen_acc = str(accession).strip()
    anahtar = f"{girilen_tax}|{girilen_acc}"

    katalog_df = yerel_katalog_yukle()
    eslesen = katalog_df[(katalog_df["tax_id"] == girilen_tax) & (katalog_df["accession"] == girilen_acc)]
    if not eslesen.empty:
        satir = eslesen.iloc[0]
        k1 = (satir["rank"] == "species") and (satir["tax_status"] == "active")
        haric = satir["excl_flag"]
        k2 = k1 and (haric == "YOK")
        canli_tam = f"{satir['scientific_name']} ({girilen_tax})"
        mesajlar = [
            "🏛️ Katman 1 (GENOFEN V20.26 Yerel Katalog) Eşleşmesi Bulundu!",
            f"• Takson Durumu: {satir['tax_status'].upper()} | Rank: {satir['rank']} | Hariç Tutma: {haric}",
        ]
        return k1, k2, canli_tam, haric, mesajlar

    cache = cache_yukle()
    if anahtar in cache:
        kayit = cache[anahtar]
        mesajlar = [f"⚡ Katman 2 (Yerel Önbellek / Cache) Hızlı Yüklendi: {anahtar}"] + kayit["mesajlar"]
        return kayit["k1"], kayit["k2"], kayit["canli_tam"], kayit["haric"], mesajlar

    kapi1_ok, kapi2_ok = False, False
    canli_adi, haric_durum = "Bilinmiyor", "YOK"
    mesajlar = ["🌐 Katman 3 (Canlı NCBI API) Sorgusu Çalıştırıldı:"]

    try:
        handle = Entrez.efetch(db="taxonomy", id=girilen_tax, retmode="xml")
        records = Entrez.read(handle)
        handle.close()
        if records:
            canli_adi = records[0].get("ScientificName", "Bilinmiyor")
            rank = records[0].get("Rank", "")
            if rank == "species":
                kapi1_ok = True
                mesajlar.append(f"✅ Kapı 1 Geçti: {canli_adi} (Rank: {rank})")
            else:
                mesajlar.append(f"⚠️ Kapı 1 Uyarısı: {canli_adi} species-rank değil ({rank}).")
    except Exception:
        mesajlar.append("❌ Kapı 1 Hatası: Geçersiz TaxId veya bağlantı yok!")

    try:
        esearch = Entrez.esearch(db="assembly", term=f"{girilen_acc}[Assembly Accession]")
        search_res = Entrez.read(esearch)
        esearch.close()
        if search_res["IdList"]:
            asm_id = search_res["IdList"][0]
            esummary = Entrez.esummary(db="assembly", id=asm_id)
            sum_res = Entrez.read(esummary)
            esummary.close()
            doc = sum_res["DocumentSummarySet"]["DocumentSummary"][0]
            asm_taxid = str(doc.get("Taxid", ""))
            excl_str = " ".join(doc.get("ExclFromRefSeq", [])).lower()

            if "metagenome" in excl_str or "mag" in excl_str:
                haric_durum = "MAG"
            elif "suppressed" in excl_str:
                haric_durum = "SUPPRESSED"

            soy_eslesti = asm_taxid == girilen_tax
            if not soy_eslesti and asm_taxid:
                h_sub = Entrez.efetch(db="taxonomy", id=asm_taxid, retmode="xml")
                rec_sub = Entrez.read(h_sub)
                h_sub.close()
                if rec_sub:
                    lineage_ids = [str(x["TaxId"]) for x in rec_sub[0].get("LineageEx", [])]
                    if girilen_tax in lineage_ids:
                        soy_eslesti = True

            if soy_eslesti and haric_durum == "YOK":
                kapi2_ok = True
                mesajlar.append(f"✅ Kapı 2 Geçti: {girilen_acc} doğrulandı.")
            else:
                mesajlar.append(f"⚠️ Kapı 2 Uyarısı: TaxId uyuşmazlığı ({asm_taxid}) veya ({haric_durum}).")
        else:
            mesajlar.append("❌ Kapı 2 Hatası: Accession bulunamadı!")
    except Exception:
        mesajlar.append("❌ Kapı 2 Hatası: NCBI bağlantısı kurulamadı.")

    canli_tam = f"{canli_adi} ({girilen_tax})"
    cache[anahtar] = {
        "k1": kapi1_ok,
        "k2": kapi2_ok,
        "canli_tam": canli_tam,
        "haric": haric_durum,
        "mesajlar": mesajlar,
    }
    cache_kaydet(cache)
    return kapi1_ok, kapi2_ok, canli_tam, haric_durum, mesajlar


@st.cache_data(show_spinner=False)
def pdb_cek_ve_analiz_et(pdb_id, pozisyon):
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    pdb_veri = urllib.request.urlopen(url, timeout=8).read().decode("utf-8")

    ca_koordinatlar = {}
    for satir in pdb_veri.splitlines():
        if satir.startswith("ATOM") and satir[12:16].strip() == "CA":
            try:
                res_no = int(satir[22:26].strip())
                if res_no not in ca_koordinatlar:
                    x = float(satir[30:38])
                    y = float(satir[38:46])
                    z = float(satir[46:54])
                    ca_koordinatlar[res_no] = np.array([x, y, z])
            except ValueError:
                continue

    if pozisyon not in ca_koordinatlar or len(ca_koordinatlar) < 5:
        return pdb_veri, "Konum verisi bulunamadı", 0.5

    hedef_koord = ca_koordinatlar[pozisyon]
    tum_koord = np.array(list(ca_koordinatlar.values()))
    mesafeler = np.linalg.norm(tum_koord - hedef_koord, axis=1)
    komsu_sayisi = int(np.sum((mesafeler > 0) & (mesafeler <= 10.0)))

    if komsu_sayisi >= 14:
        konum_etiket = f"🔴 İç Çekirdek / Gömülü (10Å Komşu: {komsu_sayisi} — Katlanma Riski Yüksek)"
        yapisal_skor = 0.85
    elif komsu_sayisi >= 8:
        konum_etiket = f"🟡 Yarı-Gömülü Geçiş Bölgesi (10Å Komşu: {komsu_sayisi})"
        yapisal_skor = 0.65
    else:
        konum_etiket = f"🟢 Dış Yüzey / Solvente Açık (10Å Komşu: {komsu_sayisi} — Yapısal Tolerans Yüksek)"
        yapisal_skor = 0.45

    return pdb_veri, konum_etiket, yapisal_skor


def ornek_veri_olustur():
    np.random.seed(42)
    kayitlar = [
        ("REF_001", "Aequorea victoria (6100)", "GCA_000710305.1", "1EMA", 65, "S65T", 0.94, True, True, "YOK", 450, 1),
        ("REF_002", "Aequorea victoria (6100)", "GCA_000710305.1", "1EMA", 66, "Y66H", 0.91, True, True, "YOK", 430, 1),
        ("REF_003", "Aequorea victoria (6100)", "GCA_000710305.1", "1EMA", 203, "T203Y", 0.89, True, True, "YOK", 410, 1),
        ("REF_004", "Escherichia coli (562)", "GCF_000005845.2", "1BTL", 70, "S70A", 0.96, True, True, "YOK", 25, 0),
        ("REF_005", "Escherichia coli (562)", "GCF_000005845.2", "1BTL", 166, "E166A", 0.93, True, True, "YOK", 18, 0),
        ("REF_006", "Escherichia coli (562)", "GCF_000005845.2", "1BTL", 104, "E104K", 0.87, True, True, "YOK", 490, 1),
        ("REF_007", "Escherichia coli (562)", "GCF_000005845.2", "1BTL", 238, "G238S", 0.90, True, True, "YOK", 495, 1),
        ("REF_008", "Bilinmeyen Metagenom (99991)", "GCA_900541235.1", "1BTL", 182, "M182T", 0.95, False, True, "MAG", 14, 0),
        ("REF_009", "Eski Takson Kaydı (11223)", "GCA_000111222.1", "1EMA", 148, "H148D", 0.92, False, False, "SUPPRESSED", 9, 0),
        ("REF_010", "Bacillus subtilis (1423)", "GCF_000009045.1", "1BTL", 244, "R244S", 0.84, True, True, "YOK", 28, 0),
    ]
    aa_kodlari = ["A12V", "L45I", "K88R", "D102E", "G120A", "V150L", "H148D", "E110K", "S72T", "N130Q"]
    for i in range(11, 31):
        gecerli = i % 3 != 0
        haric = "YOK" if gecerli else np.random.choice(["MAG", "SUPPRESSED"])
        msa = int(np.random.randint(180, 550)) if (gecerli and i % 4 != 0) else int(np.random.randint(8, 45))
        yz = round(float(np.random.uniform(0.78, 0.97)), 2)
        gercek = 1 if (gecerli and msa >= 100 and yz >= 0.82) else 0
        kayitlar.append((
            f"REF_{i:03d}",
            "Escherichia coli (562)" if gecerli else f"Hatalı Kayıt ({90000+i})",
            "GCF_000005845.2" if gecerli else f"GCA_00099{i}.1",
            "1EMA",
            int(np.random.randint(20, 220)),
            aa_kodlari[i % len(aa_kodlari)],
            yz,
            gecerli,
            gecerli,
            haric,
            msa,
            gercek,
        ))
    cols = [
        "Aday ID", "Canlı (TaxId)", "Accession", "PDB Kodu", "Pozisyon", "Değişim",
        "YZ Tahmin Skoru", "Kapı 1 (TaxId)", "Kapı 2 (Accession)", "Hariç Tutma",
        "MSA Derinliği", "Gerçek Deney Sonucu",
    ]
    return pd.DataFrame(kayitlar, columns=cols)


# --- BULUT VERİTABANI OKUMA & YAZMA FONKSİYONLARI ---
def buluttan_veri_cek():
    if supabase is not None:
        try:
            yanit = supabase.table("mutasyon_kayitlari").select("*").order("id").execute()
            if yanit.data and len(yanit.data) > 0:
                df_bulut = pd.DataFrame(yanit.data)
                return df_bulut.rename(columns={
                    "aday_id": "Aday ID",
                    "canli_taxid": "Canlı (TaxId)",
                    "accession": "Accession",
                    "pdb_kodu": "PDB Kodu",
                    "pozisyon": "Pozisyon",
                    "degisim": "Değişim",
                    "yz_tahmin_skoru": "YZ Tahmin Skoru",
                    "kapi1_taxid": "Kapı 1 (TaxId)",
                    "kapi2_accession": "Kapı 2 (Accession)",
                    "haric_tutma": "Hariç Tutma",
                    "msa_derinligi": "MSA Derinliği",
                    "gercek_deney_sonucu": "Gerçek Deney Sonucu",
                })[[
                    "Aday ID", "Canlı (TaxId)", "Accession", "PDB Kodu", "Pozisyon", "Değişim",
                    "YZ Tahmin Skoru", "Kapı 1 (TaxId)", "Kapı 2 (Accession)", "Hariç Tutma",
                    "MSA Derinliği", "Gerçek Deney Sonucu",
                ]]
        except Exception:
            pass
    return ornek_veri_olustur()


def buluta_kayit_ekle(satir_dict):
    if supabase is not None:
        try:
            supabase.table("mutasyon_kayitlari").insert({
                "aday_id": str(satir_dict["Aday ID"]),
                "canli_taxid": str(satir_dict["Canlı (TaxId)"]),
                "accession": str(satir_dict["Accession"]),
                "pdb_kodu": str(satir_dict["PDB Kodu"]),
                "pozisyon": int(satir_dict["Pozisyon"]),
                "degisim": str(satir_dict["Değişim"]),
                "yz_tahmin_skoru": float(satir_dict["YZ Tahmin Skoru"]),
                "kapi1_taxid": bool(satir_dict["Kapı 1 (TaxId)"]),
                "kapi2_accession": bool(satir_dict["Kapı 2 (Accession)"]),
                "haric_tutma": str(satir_dict["Hariç Tutma"]),
                "msa_derinligi": int(satir_dict["MSA Derinliği"]),
                "gercek_deney_sonucu": int(satir_dict["Gerçek Deney Sonucu"]),
            }).execute()
            return True
        except Exception as e:
            st.warning(f"Bulut kayıt uyarısı: {e}")
    return False


if "aday_listesi" not in st.session_state:
    st.session_state.aday_listesi = buluttan_veri_cek()


def bilimsel_kalibrasyon_hesapla(df):
    aa_skorlari = [amino_asit_analiz(d)[2] for d in df["Değişim"]]
    X = pd.DataFrame({
        "yz": df["YZ Tahmin Skoru"],
        "kapi": (df["Kapı 1 (TaxId)"] & df["Kapı 2 (Accession)"] & (df["Hariç Tutma"] == "YOK")).astype(int),
        "msa_norm": np.minimum(1.0, df["MSA Derinliği"] / 200.0),
        "aa_uyum": aa_skorlari,
    })
    y = df["Gerçek Deney Sonucu"]

    if len(y.unique()) > 1 and len(df) >= 10:
        model = LogisticRegression()
        model.fit(X, y)
        olasiliklar = model.predict_proba(X)[:, 1]
        olasiliklar = np.where(X["kapi"] == 0, 0.0, olasiliklar)

        fpr, tpr, esikler = roc_curve(y, olasiliklar)
        en_iyi_idx = np.argmax(tpr - fpr)
        optimal_esik = float(np.clip(esikler[en_iyi_idx], 0.35, 0.85))
        katsayilar = dict(zip(["YZ Skoru", "İki Kapı", "MSA Derinliği", "Biyokimya Uyumu"], [round(float(x), 3) for x in model.coef_[0]]))
    else:
        olasiliklar = np.where(X["kapi"] == 0, 0.0, X["yz"] * (0.4 + 0.6 * X["msa_norm"]))
        optimal_esik = 0.70
        katsayilar = {"Bilgi": "Otomatik öğrenme için en az 10 kayıt gereklidir"}

    etiketler = []
    for skor, kapi, haric in zip(olasiliklar, X["kapi"], df["Hariç Tutma"]):
        if haric != "YOK":
            etiketler.append(f"🔴 RED ({haric})")
        elif kapi == 0:
            etiketler.append("🟠 DÜŞÜK GÜVEN (Kanıt Kapısı Eksik)")
        elif skor >= optimal_esik:
            etiketler.append("🟢 YÜKSEK GÜVEN (Deneye Öncelikli)")
        elif skor >= optimal_esik * 0.65:
            etiketler.append("🟡 ORTA GÜVEN (Ek Kanıt Gerekli)")
        else:
            etiketler.append("🟠 UYARI (Aşırı Güven Riski)")

    return np.round(olasiliklar, 3), etiketler, round(optimal_esik, 3), katsayilar


# --- SOL PANEL ---
with st.sidebar:
    if supabase is not None:
        st.success("☁️ Bulut Veritabanı: BAĞLI (Kalıcı Kayıt Aktif)")
        if st.button("🔄 Buluttan Son Verileri Yenile"):
            st.session_state.aday_listesi = buluttan_veri_cek()
            st.rerun()
    else:
        st.info("💻 Yerel Oturum Modu (Bulut anahtarı bekleniyor)")

    st.divider()
    st.header("📂 Toplu Veri Yükle (Excel / CSV / PDF)")
    yuklenen_dosya = st.file_uploader("Excel (.xlsx), CSV veya tablo içeren PDF seçin", type=["csv", "xlsx", "pdf"])
    if yuklenen_dosya is not None:
        try:
            if yuklenen_dosya.name.endswith(".xlsx"):
                yeni_df = pd.read_excel(yuklenen_dosya, sheet_name="Mutasyon_Verileri")
            elif yuklenen_dosya.name.endswith(".pdf"):
                yeni_df = pdf_tablo_oku(yuklenen_dosya)
                if yeni_df is None:
                    st.error("PDF içinde uygun sütun yapısına sahip tablo bulunamadı.")
            else:
                yeni_df = pd.read_csv(yuklenen_dosya)

            if yeni_df is not None:
                yeni_df = yeni_df.dropna(subset=["Aday ID"])
                st.session_state.aday_listesi = yeni_df
                if supabase is not None:
                    for _, row in yeni_df.iterrows():
                        buluta_kayit_ekle(row.to_dict())
                st.success(f"{len(yeni_df)} kayıt yüklendi ve buluta aktarıldı!")
        except Exception as e:
            st.error(f"Dosya okuma hatası: {e}")

    st.divider()
    st.header("➕ Tekli Aday Mutasyon Ekle")
    aday_id = st.text_input("Aday ID", value=f"REF_{len(st.session_state.aday_listesi)+1:03d}")
    tax_id_input = st.text_input("NCBI TaxId (Örn: 562)", value="562")
    accession_input = st.text_input("NCBI Accession", value="GCF_000005845.2")
    pdb_kodu = st.text_input("PDB Yapı Kodu (3D)", value="1EMA")
    pozisyon = st.number_input("Amino Asit Pozisyonu", min_value=1, max_value=2000, value=65)
    degisim = st.text_input("Mutasyon Notasyonu", value="S65T")
    yz_skor = st.slider("Mevcut YZ Tahmin Skoru", 0.0, 1.0, 0.89)
    msa = st.number_input("Evrimsel Kanıt Derinliği (MSA)", min_value=1, max_value=1000, value=150)
    gercek_durum = st.selectbox("Referans Deney Durumu", [1, 0], format_func=lambda x: "1 - İşlevsel" if x == 1 else "0 - Etkisiz")

    if st.button("🏛️ Hibrit Doğrula ve Buluta Kaydet", type="primary"):
        with st.spinner("GENOFEN V20.26 Kataloğu / NCBI sorgulanıyor..."):
            k1, k2, canli_tam, haric, loglar = hibrit_ncbi_sorgula(tax_id_input, accession_input)
            for m in loglar:
                st.write(m)
            kayit_sozluk = {
                "Aday ID": aday_id,
                "Canlı (TaxId)": canli_tam,
                "Accession": accession_input,
                "PDB Kodu": pdb_kodu,
                "Pozisyon": pozisyon,
                "Değişim": degisim,
                "YZ Tahmin Skoru": yz_skor,
                "Kapı 1 (TaxId)": k1,
                "Kapı 2 (Accession)": k2,
                "Hariç Tutma": haric,
                "MSA Derinliği": msa,
                "Gerçek Deney Sonucu": gercek_durum,
            }
            yeni_kayit = pd.DataFrame([kayit_sozluk])
            st.session_state.aday_listesi = pd.concat([st.session_state.aday_listesi, yeni_kayit], ignore_index=True)
            if buluta_kayit_ekle(kayit_sozluk):
                st.success("☁️ Kayıt Supabase bulut veritabanına kalıcı olarak kaydedildi!")

    st.divider()
    katalog_sayisi = len(yerel_katalog_yukle())
    cache_sayisi = len(cache_yukle())
    st.caption(f"🏛️ GENOFEN V20.26 Katalog: **{katalog_sayisi}** | 💾 Cache: **{cache_sayisi}**")


# --- HESAPLAMALAR ---
df = st.session_state.aday_listesi.copy()
skorlar, etiketler, optimal_esik, katsayilar = bilimsel_kalibrasyon_hesapla(df)
df["GENOFEN-GÜVEN Skoru"] = skorlar
df["Değerlendirme Sonucu"] = etiketler
df["Biyokimyasal Etki"] = [amino_asit_analiz(d)[1] for d in df["Değişim"]]

y_gercek = df["Gerçek Deney Sonucu"]
y_tahmin_standart = (df["YZ Tahmin Skoru"] >= 0.75).astype(int)
y_tahmin_genofen = (df["GENOFEN-GÜVEN Skoru"] >= optimal_esik).astype(int)

metrikler = []
for ad, tahmin in [("Standart YZ (Filtresiz)", y_tahmin_standart), ("GENOFEN-GÜVEN (Kalibre Edilmiş)", y_tahmin_genofen)]:
    tn, fp, fn, tp = confusion_matrix(y_gercek, tahmin, labels=[0, 1]).ravel()
    prec = precision_score(y_gercek, tahmin, zero_division=0)
    rec = recall_score(y_gercek, tahmin, zero_division=0)
    f1 = f1_score(y_gercek, tahmin, zero_division=0)
    metrikler.append({
        "Yöntem": ad,
        "TP": tp,
        "FP (Hatalı Onay)": fp,
        "TN": tn,
        "FN": fn,
        "Precision": round(prec, 3),
        "Recall": round(rec, 3),
        "F1-Skoru": round(f1, 3),
    })
metrikler_df = pd.DataFrame(metrikler)

b = int(np.sum((y_tahmin_standart == y_gercek) & (y_tahmin_genofen != y_gercek)))
c = int(np.sum((y_tahmin_standart != y_gercek) & (y_tahmin_genofen == y_gercek)))
mcnemar_notu = ""
if (b + c) > 0:
    ki_kare = ((abs(b - c) - 1) ** 2) / (b + c)
    mcnemar_notu = f"McNemar Testi Ki-Kare: {ki_kare:.3f} (Duzeltilen hata sayisi: {c}, Yeni hata: {b})"

tab1, tab2 = st.tabs(["🔬 1. Aday Analizi & 3D Yapısal Konum", "📊 2. ROC Eğrisi, McNemar Testi & İstatistik"])

with tab1:
    col1, col2 = st.columns([1.35, 1])
    with col1:
        st.subheader(f"📋 Aday Mutasyonlar (Optimal Eşik: {optimal_esik})")
        st.dataframe(
            df[["Aday ID", "Canlı (TaxId)", "Değişim", "Biyokimyasal Etki", "YZ Tahmin Skoru", "GENOFEN-GÜVEN Skoru", "Değerlendirme Sonucu"]],
            use_container_width=True,
        )
        btn_col1, btn_col2 = st.columns(2)
        with btn_col1:
            csv = df.to_csv(index=False).encode("utf-8")
            st.download_button("📥 Veri Setini CSV İndir", data=csv, file_name="genofen_guven_referans.csv", mime="text/csv", use_container_width=True)
        with btn_col2:
            pdf_bytes = bilimsel_pdf_olustur(df, optimal_esik, katsayilar, metrikler_df, mcnemar_notu)
            st.download_button("📄 Bilimsel Raporu PDF İndir", data=pdf_bytes, file_name="GENOFEN_GUVEN_Analiz_Raporu.pdf", mime="application/pdf", use_container_width=True)

    with col2:
        st.subheader("🔬 3D Protein Yapısı ve Gömülülük Analizi")
        secilen_id = st.selectbox("İncelenecek Adayı Seçin:", df["Aday ID"].tolist())
        secilen_satir = df[df["Aday ID"] == secilen_id].iloc[0]
        aa_ozet, aa_risk, _ = amino_asit_analiz(secilen_satir["Değişim"])

        pdb_id = str(secilen_satir["PDB Kodu"]).strip().upper()
        poz_no = int(secilen_satir["Pozisyon"])
        try:
            pdb_veri, konum_bilgisi, _ = pdb_cek_ve_analiz_et(pdb_id, poz_no)
            st.info(
                f"**Karar:** {secilen_satir['Değerlendirme Sonucu']}\n\n"
                f"**Amino Asit:** {aa_ozet}\n\n"
                f"**Biyokimyasal Risk:** {aa_risk}\n\n"
                f"**3D Yapısal Konum:** {konum_bilgisi}"
            )
            view = py3Dmol.view(width=480, height=340)
            view.addModel(pdb_veri, "pdb")
            view.setBackgroundColor("#111827")
            view.setStyle({"cartoon": {"color": "spectrum"}})
            view.addStyle({"resi": poz_no}, {"stick": {"colorscheme": "redCarbon", "radius": 0.4}})
            view.addLabel(
                f"{secilen_satir['Değişim']} (Poz: {poz_no})",
                {"fontColor": "white", "backgroundColor": "darkred", "fontSize": 12},
                {"resi": poz_no},
            )
            view.zoomTo({"resi": poz_no})
            components.html(view._make_html(), height=360, width=500)
        except Exception as e:
            st.error(f"PDB yüklenemedi: {e}")

with tab2:
    st.subheader("📈 Bilimsel Kalibrasyon ve İstatistiksel Karşılaştırma")
    st.caption(f"Lojistik Regresyon Öğrenilen Ağırlıklar: {katsayilar} | ROC Youden Optimal Eşik Değeri: {optimal_esik}")

    st.dataframe(metrikler_df, use_container_width=True)

    if (b + c) > 0:
        ki_kare = ((abs(b - c) - 1) ** 2) / (b + c)
        st.success(rf"**McNemar Testi İstatistiği ($\chi^2$):** {ki_kare:.3f} (GENOFEN-GÜVEN ile düzeltilen hata sayısı: **{c}**, yeni hata: **{b}**)")

    g_col1, g_col2 = st.columns(2)
    with g_col1:
        fig1, ax1 = plt.subplots(figsize=(5.5, 4))
        etiket = ["Precision", "Recall", "F1-Skoru"]
        s_val = [metrikler[0]["Precision"], metrikler[0]["Recall"], metrikler[0]["F1-Skoru"]]
        g_val = [metrikler[1]["Precision"], metrikler[1]["Recall"], metrikler[1]["F1-Skoru"]]
        x = np.arange(len(etiket))
        ax1.bar(x - 0.18, s_val, 0.35, label="Standart YZ", color="#ef4444")
        ax1.bar(x + 0.18, g_val, 0.35, label="GENOFEN-GÜVEN", color="#10b981")
        ax1.set_xticks(x)
        ax1.set_xticklabels(etiket)
        ax1.set_ylim(0, 1.15)
        ax1.set_title("Performans Metrikleri Karşılaştırması")
        ax1.legend()
        st.pyplot(fig1)

    with g_col2:
        if len(y_gercek.unique()) > 1:
            fig2, ax2 = plt.subplots(figsize=(5.5, 4))
            fpr_s, tpr_s, _ = roc_curve(y_gercek, df["YZ Tahmin Skoru"])
            auc_s = roc_auc_score(y_gercek, df["YZ Tahmin Skoru"])
            fpr_g, tpr_g, _ = roc_curve(y_gercek, df["GENOFEN-GÜVEN Skoru"])
            auc_g = roc_auc_score(y_gercek, df["GENOFEN-GÜVEN Skoru"])

            ax2.plot(fpr_s, tpr_s, "--", color="#ef4444", label=f"Standart YZ (AUC = {auc_s:.2f})")
            ax2.plot(fpr_g, tpr_g, "-", linewidth=2.5, color="#10b981", label=f"GENOFEN-GÜVEN (AUC = {auc_g:.2f})")
            ax2.plot([0, 1], [0, 1], "k:", alpha=0.4)
            ax2.set_xlabel("Yanlış Pozitif Oranı (FPR)")
            ax2.set_ylabel("Doğru Pozitif Oranı (TPR)")
            ax2.set_title("ROC Eğrisi ve Ayırt Etme Gücü (AUC)")
            ax2.legend()
            st.pyplot(fig2)
