import streamlit as st
import streamlit.components.v1 as components
import pandas as pd
import py3Dmol
import urllib.request
from Bio import Entrez
from sklearn.metrics import confusion_matrix, precision_score, recall_score, f1_score
import matplotlib.pyplot as plt

Entrez.email = "genofen.arastirma@ornek.edu.tr"

st.set_page_config(page_title="GENOFEN-GÜVEN Simülasyonu", layout="wide")

st.title("🧬 GENOFEN-GÜVEN: Mutasyon Tahmin Güvenilirlik & 3D Analiz Platformu")
st.write("Yapay zekâ mutasyon tahminlerinin güvenilirliğini canlı NCBI kanıt kapıları, amino asit biyokimyası ve 3D protein yapısıyla test eden araştırma platformu.")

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
    "V": ("Valin", "Apolar (Hidrofobik)", "Nötr", 117)
}

def amino_asit_analiz(degisim_kodu):
    kod = degisim_kodu.strip().upper()
    if len(kod) < 3 or kod[0] not in AMINO_ASITLER or kod[-1] not in AMINO_ASITLER:
        return "Geçersiz mutasyon kodu (Örn: S65T yazın)", "Bilinmiyor"
    
    eski_aa = AMINO_ASITLER[kod[0]]
    yeni_aa = AMINO_ASITLER[kod[-1]]
    boyut_farki = abs(yeni_aa[3] - eski_aa[3])
    
    # Biyokimyasal değişim şiddeti
    if eski_aa[2] != yeni_aa[2] and "Nötr" not in (eski_aa[2], yeni_aa[2]):
        risk = "⚠️ Yüksek Biyokimyasal Değişim (Zıt Elektrik Yükü!)"
    elif eski_aa[1].split()[0] != yeni_aa[1].split()[0] or boyut_farki > 50:
        risk = "🟡 Orta Biyokimyasal Değişim (Polarite/Boyut Farkı)"
    else:
        risk = "🟢 Konservatif Değişim (Benzer Kimyasal Özellik)"
        
    ozet = f"**{eski_aa[0]} ({kod[0]}) ➔ {yeni_aa[0]} ({kod[-1]})** | Yük: {eski_aa[2]} ➔ {yeni_aa[2]} | Yapı: {eski_aa[1]} ➔ {yeni_aa[1]} | Kütle Farkı: {boyut_farki} Da"
    return ozet, risk

# --- 1. CANLI NCBI DOĞRULAMA (SOY AĞACI DESTEKLİ) ---
def ncbi_canli_sorgula(tax_id, accession):
    kapi1_ok = False
    kapi2_ok = False
    canli_adi = "Bilinmiyor"
    haric_durum = "YOK"
    mesajlar = []
    girilen_tax = str(tax_id).strip()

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
        mesajlar.append("❌ Kapı 1 Hatası: Geçersiz veya silinmiş TaxId!")

    try:
        esearch = Entrez.esearch(db="assembly", term=f"{accession.strip()}[Assembly Accession]")
        search_res = Entrez.read(esearch)
        esearch.close()
        if search_res["IdList"]:
            asm_id = search_res["IdList"][0]
            esummary = Entrez.esummary(db="assembly", id=asm_id)
            sum_res = Entrez.read(esummary)
            esummary.close()
            doc = sum_res["DocumentSummarySet"]["DocumentSummary"][0]
            
            asm_taxid = str(doc.get("Taxid", ""))
            excluded = doc.get("ExclFromRefSeq", [])
            excl_str = " ".join(excluded).lower()
            
            if "metagenome" in excl_str or "mag" in excl_str:
                haric_durum = "MAG"
            elif "suppressed" in excl_str:
                haric_durum = "SUPPRESSED"
                
            soy_eslesti = (asm_taxid == girilen_tax)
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
                mesajlar.append(f"✅ Kapı 2 Geçti: {accession} doğrulandı (Assembly TaxId: {asm_taxid}).")
            else:
                mesajlar.append(f"⚠️ Kapı 2 Uyarısı: TaxId uyuşmazlığı ({asm_taxid}) veya hariç tutma ({haric_durum}).")
        else:
            mesajlar.append("❌ Kapı 2 Hatası: Accession kaydı bulunamadı!")
    except Exception:
        mesajlar.append("❌ Kapı 2 Hatası: NCBI Assembly bağlantısı kurulamadı.")

    return kapi1_ok, kapi2_ok, f"{canli_adi} ({girilen_tax})", haric_durum, mesajlar

# --- 2. BAŞLANGIÇ VERİ SETİ ---
if "aday_listesi" not in st.session_state:
    st.session_state.aday_listesi = pd.DataFrame([
        {
            "Aday ID": "MUT_001", "Canlı (TaxId)": "Escherichia coli (562)", "Accession": "GCF_000005845.2",
            "PDB Kodu": "1EMA", "Pozisyon": 65, "Değişim": "S65T", "YZ Tahmin Skoru": 0.92,
            "Kapı 1 (TaxId)": True, "Kapı 2 (Accession)": True, "Hariç Tutma": "YOK", "MSA Derinliği": 420, "Gerçek Deney Sonucu": 1
        },
        {
            "Aday ID": "MUT_002", "Canlı (TaxId)": "Bilinmeyen Suş (99999)", "Accession": "GCA_001234567.1",
            "PDB Kodu": "1EMA", "Pozisyon": 148, "Değişim": "H148D", "YZ Tahmin Skoru": 0.95,
            "Kapı 1 (TaxId)": False, "Kapı 2 (Accession)": True, "Hariç Tutma": "MAG", "MSA Derinliği": 12, "Gerçek Deney Sonucu": 0
        },
        {
            "Aday ID": "MUT_003", "Canlı (TaxId)": "Bacillus subtilis (1423)", "Accession": "GCF_000009045.1",
            "PDB Kodu": "1EMA", "Pozisyon": 203, "Değişim": "T203Y", "YZ Tahmin Skoru": 0.88,
            "Kapı 1 (TaxId)": True, "Kapı 2 (Accession)": True, "Hariç Tutma": "YOK", "MSA Derinliği": 35, "Gerçek Deney Sonucu": 0
        },
        {
            "Aday ID": "MUT_004", "Canlı (TaxId)": "Saccharomyces cerevisiae (4932)", "Accession": "GCF_000146045.2",
            "PDB Kodu": "1EMA", "Pozisyon": 66, "Değişim": "Y66H", "YZ Tahmin Skoru": 0.91,
            "Kapı 1 (TaxId)": True, "Kapı 2 (Accession)": True, "Hariç Tutma": "YOK", "MSA Derinliği": 310, "Gerçek Deney Sonucu": 1
        },
        {
            "Aday ID": "MUT_005", "Canlı (TaxId)": "Eski Takson (12345)", "Accession": "GCA_999888777.1",
            "PDB Kodu": "1EMA", "Pozisyon": 110, "Değişim": "E110K", "YZ Tahmin Skoru": 0.86,
            "Kapı 1 (TaxId)": False, "Kapı 2 (Accession)": False, "Hariç Tutma": "SUPPRESSED", "MSA Derinliği": 8, "Gerçek Deney Sonucu": 0
        }
    ])

# --- 3. GÜVENİLİRLİK ALGORİTMASI ---
def guven_hesapla(satir):
    if satir["Hariç Tutma"] != "YOK":
        return 0.0, f"🔴 RED ({satir['Hariç Tutma']})"
    if not (satir["Kapı 1 (TaxId)"] and satir["Kapı 2 (Accession)"]):
        return 0.15, "🟠 DÜŞÜK GÜVEN (Kanıt Kapısı Eksik)"
    
    kanit_katsayisi = min(1.0, satir["MSA Derinliği"] / 100.0)
    skor = round(satir["YZ Tahmin Skoru"] * (0.4 + 0.6 * kanit_katsayisi), 3)
    
    if skor >= 0.75:
        return skor, "🟢 YÜKSEK GÜVEN (Deneye Öncelikli)"
    elif skor >= 0.50:
        return skor, "🟡 ORTA GÜVEN (Ek Kanıt Gerekli)"
    else:
        return skor, "🟠 UYARI (Yetersiz Kanıt / Aşırı Güven Riski)"

# --- SOL PANEL: TEKLİ EKLEME VE TOPLU CSV YÜKLEME ---
with st.sidebar:
    st.header("📂 Toplu Referans Veri Yükle (CSV)")
    yuklenen_dosya = st.file_uploader("Hazırladığınız referans CSV dosyasını seçin", type=["csv"])
    if yuklenen_dosya is not None:
        try:
            yeni_df = pd.read_csv(yuklenen_dosya)
            st.session_state.aday_listesi = yeni_df
            st.success(f"{len(yeni_df)} kayıt başarıyla yüklendi!")
        except Exception as e:
            st.error(f"CSV okuma hatası: {e}")

    st.divider()
    st.header("➕ Tekli Aday Mutasyon Ekle")
    aday_id = st.text_input("Aday ID", value=f"MUT_{len(st.session_state.aday_listesi)+1:03d}")
    tax_id_input = st.text_input("NCBI TaxId (Örn: 562)", value="562")
    accession_input = st.text_input("NCBI Accession (Örn: GCF_000005845.2)", value="GCF_000005845.2")
    pdb_kodu = st.text_input("PDB Yapı Kodu (3D)", value="1EMA")
    pozisyon = st.number_input("Amino Asit Pozisyonu", min_value=1, max_value=2000, value=65)
    degisim = st.text_input("Mutasyon Notasyonu (Örn: S65T, H148D)", value="S65T")
    yz_skor = st.slider("Mevcut YZ Tahmin Skoru", 0.0, 1.0, 0.89)
    msa = st.number_input("Evrimsel Kanıt Derinliği (MSA)", min_value=1, max_value=1000, value=150)
    gercek_durum = st.selectbox("Referans Deney Durumu", [1, 0], format_func=lambda x: "1 - Gerçekte İşlevsel" if x == 1 else "0 - Gerçekte Etkisiz")

    if st.button("🌐 NCBI'dan Doğrula ve Kaydet", type="primary"):
        with st.spinner("NCBI Taxonomy ve Assembly sorgulanıyor..."):
            k1, k2, canli_tam, haric, loglar = ncbi_canli_sorgula(tax_id_input, accession_input)
            for m in loglar:
                st.write(m)
            
            yeni_kayit = pd.DataFrame([{
                "Aday ID": aday_id, "Canlı (TaxId)": canli_tam, "Accession": accession_input,
                "PDB Kodu": pdb_kodu, "Pozisyon": pozisyon, "Değişim": degisim,
                "YZ Tahmin Skoru": yz_skor, "Kapı 1 (TaxId)": k1,
                "Kapı 2 (Accession)": k2, "Hariç Tutma": haric, "MSA Derinliği": msa,
                "Gerçek Deney Sonucu": gercek_durum
            }])
            st.session_state.aday_listesi = pd.concat([st.session_state.aday_listesi, yeni_kayit], ignore_index=True)
            st.success(f"{aday_id} canlı verilerle doğrulandı ve eklendi!")

# --- HESAPLAMALAR VE SEKMELER ---
df = st.session_state.aday_listesi.copy()
sonuclar = df.apply(guven_hesapla, axis=1)
df["GENOFEN-GÜVEN Skoru"] = [s[0] for s in sonuclar]
df["Değerlendirme Sonucu"] = [s[1] for s in sonuclar]
df["Biyokimyasal Etki"] = [amino_asit_analiz(d)[1] for d in df["Değişim"]]

tab1, tab2 = st.tabs(["🔬 1. Aday Analizi, Amino Asit Biyokimyası & 3D Görünüm", "📊 2. Karşılaştırmalı İstatistik & F1-Skoru"])

# === SEKME 1 ===
with tab1:
    col1, col2 = st.columns([1.35, 1])

    with col1:
        st.subheader("📋 Aday Mutasyonlar ve Güvenilirlik Tablosu")
        st.dataframe(
            df[["Aday ID", "Canlı (TaxId)", "Değişim", "Biyokimyasal Etki", "YZ Tahmin Skoru", "GENOFEN-GÜVEN Skoru", "Değerlendirme Sonucu"]],
            use_container_width=True
        )
        csv = df.to_csv(index=False).encode('utf-8')
        st.download_button("📥 Sonuçları / Şablonu CSV Olarak İndir", data=csv, file_name="genofen_guven_veri_seti.csv", mime="text/csv")

    with col2:
        st.subheader("🔬 3D Protein Yapısı ve Amino Asit Analizi")
        secilen_id = st.selectbox("İncelenecek Adayı Seçin:", df["Aday ID"].tolist())
        secilen_satir = df[df["Aday ID"] == secilen_id].iloc[0]
        
        aa_ozet, aa_risk = amino_asit_analiz(secilen_satir["Değişim"])
        st.info(f"**Güvenilirlik:** {secilen_satir['Değerlendirme Sonucu']}\n\n**Amino Asit Analizi:** {aa_ozet}\n\n**Biyokimyasal Risk:** {aa_risk}")
        
        pdb_id = secilen_satir["PDB Kodu"].strip().upper()
        try:
            url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
            pdb_veri = urllib.request.urlopen(url).read().decode("utf-8")
            
            view = py3Dmol.view(width=480, height=350)
            view.addModel(pdb_veri, "pdb")
            view.setBackgroundColor("#111827")
            view.setStyle({'cartoon': {'color': 'spectrum'}})
            view.addStyle({'resi': int(secilen_satir['Pozisyon'])}, {'stick': {'colorscheme': 'redCarbon', 'radius': 0.4}})
            view.addLabel(
                f"{secilen_satir['Değişim']} (Poz: {secilen_satir['Pozisyon']})",
                {'fontColor': 'white', 'backgroundColor': 'darkred', 'fontSize': 12},
                {'resi': int(secilen_satir['Pozisyon'])}
            )
            view.zoomTo({'resi': int(secilen_satir['Pozisyon'])})
            components.html(view._make_html(), height=370, width=500)
        except Exception as e:
            st.error(f"PDB yapısı yüklenemedi ({pdb_id}): {e}")

# === SEKME 2 ===
with tab2:
    st.subheader("📈 Yöntem Karşılaştırması: Standart YZ Tahmini vs. GENOFEN-GÜVEN")
    
    y_gercek = df["Gerçek Deney Sonucu"]
    y_tahmin_standart = (df["YZ Tahmin Skoru"] >= 0.75).astype(int)
    y_tahmin_genofen = (df["GENOFEN-GÜVEN Skoru"] >= 0.75).astype(int)

    metrikler = []
    for ad, tahmin in [("Standart YZ (Filtresiz)", y_tahmin_standart), ("GENOFEN-GÜVEN (İki Kapılı)", y_tahmin_genofen)]:
        tn, fp, fn, tp = confusion_matrix(y_gercek, tahmin, labels=[0, 1]).ravel()
        prec = precision_score(y_gercek, tahmin, zero_division=0)
        rec = recall_score(y_gercek, tahmin, zero_division=0)
        f1 = f1_score(y_gercek, tahmin, zero_division=0)
        metrikler.append({
            "Yöntem": ad, "TP (Doğru Onay)": tp, "FP (Yanlış Güven / Hata)": fp,
            "TN (Doğru Red)": tn, "FN (Kaçırılan)": fn,
            "Precision (Kesinlik)": round(prec, 3), "Recall (Duyarlılık)": round(rec, 3), "F1-Skoru": round(f1, 3)
        })

    metrik_df = pd.DataFrame(metrikler)
    st.dataframe(metrik_df, use_container_width=True)

    fig, ax = plt.subplots(figsize=(8, 3.8))
    x_etiketler = ["Precision (Kesinlik)", "Recall (Duyarlılık)", "F1-Skoru"]
    standart_degerler = [metrik_df.loc[0, "Precision (Kesinlik)"], metrik_df.loc[0, "Recall (Duyarlılık)"], metrik_df.loc[0, "F1-Skoru"]]
    genofen_degerler = [metrik_df.loc[1, "Precision (Kesinlik)"], metrik_df.loc[1, "Recall (Duyarlılık)"], metrik_df.loc[1, "F1-Skoru"]]

    x = range(len(x_etiketler))
    ax.bar([i - 0.18 for i in x], standart_degerler, width=0.35, label="Standart YZ (Filtresiz)", color="#ef4444")
    ax.bar([i + 0.18 for i in x], genofen_degerler, width=0.35, label="GENOFEN-GÜVEN", color="#10b981")
    ax.set_xticks(x)
    ax.set_xticklabels(x_etiketler)
    ax.set_ylim(0, 1.15)
    ax.set_ylabel("Skor (0 - 1)")
    ax.set_title("Hatalı Tahminleri Azaltma ve F1-Skoru Karşılaştırması")
    ax.legend()
    st.pyplot(fig)