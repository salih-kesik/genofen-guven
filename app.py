"""
GENOFEN-GÜVEN V22.0 — Bilimsel Mutasyon Analizi, Referans Doğrulama ve Güvenilirlik Platformu.
TÜBİTAK 2204-A Araştırma Projesi Sürümü.
"""
import io
import os
from datetime import datetime, timezone
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import py3Dmol
import streamlit as st
import streamlit.components.v1 as components

from modules.security import biyogüvenlik_denetimi, gizli_anahtar_maskele, GÜVENLİ_MODEL_PROTEİNLER
from modules.taxonomy import ncbi_takson_dogrula
from modules.reference_validation import sekiz_kanit_kapisi_calistir
from modules.sequence_analysis import (
    MODEL_CDS_ORNEKLERI, GENETIC_CODE_TABLES,
    translasyon_yap, nokta_ve_indel_mutasyon_analiz, protein_mutasyon_notasyonu_ayristir
)
from modules.biochemistry import (
    AMINO_ACID_PROPERTIES, biyokimyasal_degisim_analizi,
    yan_zincir_net_yuku_hesapla, protein_izoelektrik_noktasi_hesapla
)
from modules.structure_analysis import (
    pdb_ustveri_al, pdbe_sifts_uniprot_eslestir,
    pdb_zincir_ve_kalinti_analiz, alphafold_guven_al
)
from modules.conservation import msa_analiz_et
from modules.experimental_evidence import (
    europe_pmc_kaynak_dogrula, mavedb_deney_dogrula, deneysel_veri_seti_denetle
)
from modules.prediction import (
    OZELLIK_SUTUNLARI, protein_gruplu_veri_bol, yorumlanabilir_model_egit
)
from modules.calibration import (
    validasyondan_esik_belirle, sekiz_boyutlu_guven_profili_olustur
)
from modules.statistics import (
    tam_siniflandirma_metrikleri, mcnemar_testi_hesapla, ablasyon_analizi_calistir
)
from modules.data_validation import (
    dataframe_sema_dogrula, pdf_tablo_ice_aktar, dosya_icerik_hash_hesapla
)
from modules.reporting import (
    YAZILIM_SURUMU, AKADEMIK_KAYNAKCA, bilimsel_pdf_rapor_uret, excel_rapor_uret
)
from database.supabase_manager import SupabaseVeritabaniYoneticisi

st.set_page_config(page_title="GENOFEN-GÜVEN V22.0", layout="wide")

# --- SUPABASE BAĞLANTI YÖNETİCİSİ ---
@st.cache_resource
def db_yoneticisi_al():
    try:
        url = st.secrets.get("SUPABASE_URL", "")
        key = st.secrets.get("SUPABASE_KEY", "")
    except Exception:
        url, key = "", ""
    return SupabaseVeritabaniYoneticisi(url, key)

db = db_yoneticisi_al()

# --- BAŞLANGIÇ VERİ YÜKLEME (GERÇEK LİTERATÜR ARŞİVİ VE SENTETİK DEMO KESİN AYRIMI) ---
def baslangic_verisi_yukle() -> pd.DataFrame:
    gercek_yol = "datasets/experimental/kurate_literatur_referans_seti.csv"
    if os.path.exists(gercek_yol):
        res = dataframe_sema_dogrula(pd.read_csv(gercek_yol))
        if res["gecerli"]:
            return res["df"]
    return pd.DataFrame()

if "veri_havuzu" not in st.session_state:
    st.session_state.veri_havuzu = baslangic_verisi_yukle()
if "yuklenen_dosya_hashleri" not in st.session_state:
    st.session_state.yuklenen_dosya_hashleri = set()
if "son_kapi_sonucu" not in st.session_state:
    st.session_state.son_kapi_sonucu = None
if "son_biyo_sonucu" not in st.session_state:
    st.session_state.son_biyo_sonucu = None
if "son_yapi_sonucu" not in st.session_state:
    st.session_state.son_yapi_sonucu = None
if "son_model_sonucu" not in st.session_state:
    st.session_state.son_model_sonucu = None

# --- ÜST BAŞLIK VE VERİ TÜRÜ UYARI BANDI ---
st.title(f"🧬 {YAZILIM_SURUMU} — Bilimsel Mutasyon Analizi ve Güvenilirlik Platformu")
st.caption(
    "TÜBİTAK 2204-A Araştırma Projesi | Referans Doğrulama (G1–G8), Biyokimya, 3B Yapı (SIFTS/RSA/AlphaFold), "
    "Veri Sızıntısız Makine Öğrenmesi ve Biyoistatistik Modülleri"
)

# --- SOL YAN PANEL: DOSYA İÇE AKTARMA VE BİYOGÜVENLİK DURUMU ---
with st.sidebar:
    st.header("🗄️ Veri Havuzu ve Bağlantı")
    if db.bagli_mi:
        st.success(f"Supabase Bulut: BAĞLI ({gizli_anahtar_maskele(db.key)})")
    else:
        st.warning(f"Yerel Oturum Modu: {db.baglanti_hatasi}")

    df_aktif = st.session_state.veri_havuzu
    n_gercek = int((df_aktif["veri_turu"] == "GERCEK_DENEYSEL").sum()) if (not df_aktif.empty and "veri_turu" in df_aktif.columns) else 0
    n_sentetik = int((df_aktif["veri_turu"] == "SENTETIK_DEMO").sum()) if (not df_aktif.empty and "veri_turu" in df_aktif.columns) else 0

    col_m1, col_m2 = st.columns(2)
    col_m1.metric("Gerçek Literatür", n_gercek)
    col_m2.metric("Sentetik Demo", n_sentetik)

    if n_sentetik > 0:
        st.error("⚠️ DİKKAT: Havuzda SENTETİK DEMO kayıtları mevcut. Model eğitiminde otomatik olarak dışlanır.")

    st.divider()
    st.subheader("📂 Veri Seti İçe Aktar (CSV / XLSX / PDF)")
    yuklenen = st.file_uploader(
        "Standart GENOFEN şemasına uygun dosya seçin",
        type=["csv", "xlsx", "pdf"],
        key="ana_dosya_yukleyici"
    )
    if yuklenen is not None:
        baytlar = yuklenen.getvalue()
        f_hash = dosya_icerik_hash_hesapla(baytlar)
        if f_hash not in st.session_state.yuklenen_dosya_hashleri:
            try:
                if yuklenen.name.endswith(".csv"):
                    dogrulama = dataframe_sema_dogrula(pd.read_csv(io.BytesIO(baytlar)))
                elif yuklenen.name.endswith(".xlsx"):
                    xl = pd.ExcelFile(io.BytesIO(baytlar))
                    sayfa = "Mutasyon_Verileri" if "Mutasyon_Verileri" in xl.sheet_names else xl.sheet_names[0]
                    dogrulama = dataframe_sema_dogrula(pd.read_excel(xl, sheet_name=sayfa))
                else:
                    dogrulama = pdf_tablo_ice_aktar(io.BytesIO(baytlar))

                if not dogrulama["gecerli"]:
                    st.error(f"Dosya doğrulama reddedildi: {dogrulama['hata']}")
                else:
                    yeni_df = dogrulama["df"]
                    birlesik = pd.concat([st.session_state.veri_havuzu, yeni_df], ignore_index=True)
                    birlesik = birlesik.drop_duplicates(subset=["_benzersiz_imza"], keep="first").reset_index(drop=True)
                    st.session_state.veri_havuzu = birlesik
                    st.session_state.yuklenen_dosya_hashleri.add(f_hash)
                    st.success(
                        f"{dogrulama['toplam_gecerli']} geçerli kayıt eklendi "
                        f"(Mükerrer elenen: {dogrulama['mukerrer_elenen']})."
                    )
                    if db.bagli_mi:
                        basarili_yazilan = 0
                        hatalar = []
                        for _, r in yeni_df.iterrows():
                            ok_db, msj_db = db.kayit_ekle(r.to_dict())
                            if ok_db:
                                basarili_yazilan += 1
                            else:
                                hatalar.append(msj_db)
                        if basarili_yazilan > 0:
                            st.info(f"Buluta yazılan yeni kayıt: {basarili_yazilan}")
                        if hatalar:
                            st.warning(f"Bulut kayıt uyarıları ({len(hatalar)}): {hatalar[0]}")
            except Exception as e:
                st.error(f"Dosya işleme hatası: {type(e).__name__} — {e}")
        else:
            st.caption("Bu dosya mevcut oturumda zaten içe aktarıldı (Mükerrer yükleme engellendi).")

    if st.button("🧪 Sentetik Demo Veri Setini Yükle (Eğitim Testi İçin)"):
        demo_yol = "datasets/synthetic_demo/sentetik_egitim_demo_seti.csv"
        if os.path.exists(demo_yol):
            res_d = dataframe_sema_dogrula(pd.read_csv(demo_yol))
            if res_d["gecerli"]:
                birlesik = pd.concat([st.session_state.veri_havuzu, res_d["df"]], ignore_index=True)
                birlesik = birlesik.drop_duplicates(subset=["_benzersiz_imza"], keep="first").reset_index(drop=True)
                st.session_state.veri_havuzu = birlesik
                st.warning("Sentetik demo verileri yüklendi. Bu veriler yalnızca yazılım işleyişini göstermek içindir; gerçek bilimsel kanıt değildir.")

# --- 12 SEKMELİ ANA NAVİGASYON ---
sekmeler = st.tabs([
    "1. Ana Sayfa",
    "2. Referans Gen ve Protein Doğrulama",
    "3. Genetik Değişim Analizi",
    "4. Amino Asit Biyokimyası",
    "5. 3B Protein Görüntüleme",
    "6. Dizisel Kanıtlar",
    "7. Deneysel Veri Arşivi",
    "8. Model Validasyonu",
    "9. İstatistiksel Analiz",
    "10. Bilimsel Kaynakça",
    "11. Rapor Oluşturma",
    "12. Sistem Denetimi"
])

# ==============================================================================
# SEKME 1: ANA SAYFA
# ==============================================================================
with sekmeler[0]:
    st.subheader("Proje Amacı ve Bilimsel Metodoloji Çerçevesi")
    st.markdown(
        """
        **GENOFEN-GÜVEN V22.0**, genetik varyantların (mutasyonların) protein düzeyindeki fizikokimyasal,
        yapısal ve evrimsel etkilerini **doğrulanabilir biyolojik veritabanları** üzerinden incelemek ve
        hesaplamalı tahminlerin güvenilirliğini **veri sızıntısız istatistiksel yöntemlerle** ölçmek için
        tasarlanmış bir bilimsel araştırma platformudur.
        """
    )
    c1, c2, c3 = st.columns(3)
    c1.info(
        "**1. Nedensellik Ayrımı**\n\n"
        "• Genetik değişim $\\neq$ Protein işlev kaybı\n"
        "• Protein işlev değişimi $\\neq$ Organizma fenotipi\n"
        "Her biyolojik katman bağımsız kanıt gerektirir."
    )
    c2.info(
        "**2. Sekiz Kanıt Kapısı (G1–G8)**\n\n"
        "• Veri kalitesi ile biyolojik tahmin ayrılır.\n"
        "• Bağlantı hataları biyolojik geçersizlik sayılmaz.\n"
        "• Eksik veri sıfır veya tahminle doldurulmaz."
    )
    c3.info(
        "**3. Bağımsız Validasyon İlkesi**\n\n"
        "• Protein grubu bazlı %60 Eğitim / %20 Validasyon / %20 Test.\n"
        "• Karar eşiği yalnızca validasyon setinden belirlenir.\n"
        "• Sentetik veriler gerçek deneylerden kesin ayrılır."
    )

    st.subheader("Güvenli Model Protein Kataloğu (Eğitimsel ve Temel Bilim Referansları)")
    st.dataframe(pd.DataFrame.from_dict(GÜVENLİ_MODEL_PROTEİNLER, orient="index").reset_index().rename(columns={"index": "UniProt"}), use_container_width=True)

# ==============================================================================
# SEKME 2: REFERANS GEN VE PROTEİN DOĞRULAMA (G1 - G8 KANIT KAPILARI)
# ==============================================================================
with sekmeler[1]:
    st.subheader("Sekiz Kanıt Kapısı (G1–G8) ile Canlı Referans Doğrulama")
    st.write("Her kapı **DOGRULANDI**, **CELISKILI_VERI**, **YETERSIZ_KANIT**, **BAGLANTI_HATASI** veya **UYGULANAMAZ** durumlarından birini gerekçesiyle üretir.")

    col_g1, col_g2, col_g3 = st.columns(3)
    with col_g1:
        inp_tax = st.text_input("NCBI TaxId (G1)", value="9606")
        inp_acc = st.text_input("NCBI Assembly Accession (G2)", value="GCF_000001405.40")
        inp_gen = st.text_input("Gen Sembolü (G3)", value="HBB")
    with col_g2:
        inp_unp = st.text_input("UniProtKB Erişim No (G4)", value="P68871")
        inp_deg = st.text_input("Mutasyon Notasyonu (G5)", value="E7V")
        inp_poz = st.number_input("Kullanıcı Pozisyon Beyanı (G5)", min_value=1, max_value=10000, value=7)
    with col_g3:
        inp_pdb = st.text_input("RCSB PDB Kodu (G6)", value="1HBB")
        inp_ch = st.text_input("PDB Protein Zinciri (G6)", value="B")
        inp_ref = st.text_input("Akademik Kaynak DOI / PMID / MaveDB URN (G8)", value="10.1038/s41586-021-03819-2")

    guvenli_mi, guvenlik_msj = biyogüvenlik_denetimi(f"{inp_gen} {inp_unp} {inp_deg}")
    if not guvenli_mi:
        st.error(guvenlik_msj)
    elif st.button("🔍 Sekiz Kanıt Kapısını (G1–G8) Çalıştır", type="primary"):
        with st.spinner("NCBI, UniProt, RCSB PDB, PDBe SIFTS ve Europe PMC sorgulanıyor..."):
            aday_veri = {
                "tax_id": inp_tax, "accession": inp_acc, "gen_adi": inp_gen,
                "uniprot_acc": inp_unp, "degisim": inp_deg, "pozisyon": int(inp_poz),
                "pdb_kodu": inp_pdb, "pdb_zincir": inp_ch, "kaynak_id": inp_ref
            }
            sonuc_g = sekiz_kanit_kapisi_calistir(aday_veri)
            st.session_state.son_kapi_sonucu = sonuc_g

    if st.session_state.son_kapi_sonucu:
        res_g = st.session_state.son_kapi_sonucu
        st.markdown(f"**Genel Referans Veri Durumu:** `{res_g['genel_veri_durumu']}` (Doğrulanan: {res_g['dogrulanan_kapi_sayisi']}/8)")
        kapi_satirlari = []
        kapi_adlari = {
            "G1": "G1 — Takson Kimliği (NCBI Taxonomy)",
            "G2": "G2 — Genom Erişim Numarası (NCBI Assembly)",
            "G3": "G3 — Gen / Transkript Eşleşmesi (NCBI Gene)",
            "G4": "G4 — Referans Protein Dizisi (UniProtKB)",
            "G5": "G5 — Mutasyon Notasyonu, Pozisyon ve WT AA",
            "G6": "G6 — PDB, UniProt, Zincir ve Kalıntı (SIFTS)",
            "G7": "G7 — Protein İşlevi ve Alan Bağlamı (InterPro/Pfam)",
            "G8": "G8 — Akademik Kaynak ve Deneysel Kanıt (Europe PMC/MaveDB)"
        }
        for k_kod, k_ad in kapi_adlari.items():
            detay = res_g["kapilar"][k_kod]
            kapi_satirlari.append({
                "Kanıt Kapısı": k_ad,
                "Durum": detay["durum"],
                "Bilimsel Gerekçe": detay["gerekce"]
            })
        st.dataframe(pd.DataFrame(kapi_satirlari), use_container_width=True)
        st.info(
            f"**Bu sonuç ne anlama gelir / ne anlama gelmez?** {res_g['bilimsel_not']}"
        )

# ==============================================================================
# SEKME 3: GENETİK DEĞİŞİM ANALİZİ (SANAL MUTASYON EĞİTİM MODÜLÜ)
# ==============================================================================
with sekmeler[2]:
    st.subheader("Sanal Mutasyon Eğitim ve Moleküler Dizi Analizi Modülü")
    secilen_ornek_key = st.selectbox(
        "Önceden Tanımlanmış Güvenli Model CDS Seçin:",
        list(MODEL_CDS_ORNEKLERI.keys()),
        format_func=lambda k: MODEL_CDS_ORNEKLERI[k]["baslik"]
    )
    ornek_bilgi = MODEL_CDS_ORNEKLERI[secilen_ornek_key]
    st.caption(ornek_bilgi["aciklama"])

    tablo_secimi = st.selectbox(
        "Genetik Kod Tablosu:",
        list(GENETIC_CODE_TABLES.keys()),
        format_func=lambda tid: GENETIC_CODE_TABLES[tid]["ad"]
    )

    col_d1, col_d2 = st.columns(2)
    with col_d1:
        ref_cds_inp = st.text_area("Referans Kodlayıcı DNA (5' -> 3' CDS):", value=ornek_bilgi["cds"], height=120)
    with col_d2:
        varsayilan_mut = ornek_bilgi["cds"][:19] + "T" + ornek_bilgi["cds"][20:] if secilen_ornek_key == "HBB_Exon1_Baslangic" else ornek_bilgi["cds"]
        mut_cds_inp = st.text_area("İncelenecek Mutant DNA (5' -> 3' CDS):", value=varsayilan_mut, height=120)

    if st.button("🧬 Transkripsiyon (mRNA), Translasyon ve Mutasyon Sınıfını Analiz Et"):
        analiz_dna = nokta_ve_indel_mutasyon_analiz(ref_cds_inp, mut_cds_inp, tablo_id=tablo_secimi)
        if not analiz_dna["gecerli"]:
            st.error(analiz_dna["hata"])
        else:
            st.success(f"**Tespit Edilen Moleküler Değişim Sınıfı:** {analiz_dna['mutasyon_sinifi']} | **Protein Düzeyi:** `{analiz_dna['protein_degisimi']}`")
            c_r, c_m = st.columns(2)
            with c_r:
                st.markdown("**Referans (Yabanıl Tip) Akışı**")
                st.text(f"mRNA (5'->3'): {analiz_dna['referans']['mrna'][:90]}...")
                st.text(f"Kodonlar: {' '.join(analiz_dna['referans']['mrna_kodonlar'][:15])}")
                st.code(analiz_dna["referans"]["protein"])
            with c_m:
                st.markdown("**Mutant Dizi Akışı**")
                st.text(f"mRNA (5'->3'): {analiz_dna['mutant']['mrna'][:90]}...")
                st.text(f"Kodonlar: {' '.join(analiz_dna['mutant']['mrna_kodonlar'][:15])}")
                st.code(analiz_dna["mutant"]["protein"])
            st.warning(f"**Bilimsel Sınırlandırma:** {analiz_dna['bilimsel_uyari']}")

# ==============================================================================
# SEKME 4: AMİNO ASİT BİYOKİMYASI
# ==============================================================================
with sekmeler[3]:
    st.subheader("20 Standart Amino Asit Biyokimyası ve pH Bağlamlı İyonlaşma Analizi")
    col_b1, col_b2, col_b3 = st.columns(3)
    aa_kodlari = sorted(AMINO_ACID_PROPERTIES.keys())
    wt_sec = col_b1.selectbox("Referans (Yabanıl Tip) Amino Asit:", aa_kodlari, index=aa_kodlari.index("E"), format_func=lambda k: f"{k} — {AMINO_ACID_PROPERTIES[k]['ad_tr']}")
    mut_sec = col_b2.selectbox("Mutant Amino Asit:", aa_kodlari, index=aa_kodlari.index("V"), format_func=lambda k: f"{k} — {AMINO_ACID_PROPERTIES[k]['ad_tr']}")
    ph_degeri = col_b3.slider("Ortam pH Değeri (Henderson-Hasselbalch):", min_value=2.0, max_value=12.0, value=7.4, step=0.1)

    biyo_res = biyokimyasal_degisim_analizi(wt_sec, mut_sec, ph=ph_degeri)
    st.session_state.son_biyo_sonucu = biyo_res

    m1, m2, m3, m4 = st.columns(4)
    m1.metric("Grantham Uzaklığı", f"{biyo_res['grantham_uzakligi']}", biyo_res["grantham_sinifi"])
    m2.metric("BLOSUM62 Skoru", f"{biyo_res['blosum62_skoru']}")
    m3.metric("Yan Zincir Hacim Farkı", f"{biyo_res['yan_zincir_hacim_farki_A3']:+.1f} Å³")
    m4.metric(f"Net Yük Farkı (pH {ph_degeri})", f"{biyo_res['net_yuk_farki']:+.3f}")

    detay_tablo = pd.DataFrame([
        {"Parametre": "Kalıntı Kütlesi (Peptit Bağı İçi, Da)", "Referans": AMINO_ACID_PROPERTIES[wt_sec]["kalinti_kutle"], "Mutant": AMINO_ACID_PROPERTIES[mut_sec]["kalinti_kutle"], "Fark": biyo_res["kalinti_kutle_farki_Da"]},
        {"Parametre": "Serbest Molekül Kütlesi (Da)", "Referans": AMINO_ACID_PROPERTIES[wt_sec]["mol_kutle"], "Mutant": AMINO_ACID_PROPERTIES[mut_sec]["mol_kutle"], "Fark": biyo_res["mol_kutle_farki_Da"]},
        {"Parametre": "Yan Zincir Hacmi (Å³ — Zamyatnin)", "Referans": biyo_res["wt_hacim_A3"], "Mutant": biyo_res["mut_hacim_A3"], "Fark": biyo_res["yan_zincir_hacim_farki_A3"]},
        {"Parametre": "Kyte-Doolittle Hidropati İndeksi", "Referans": biyo_res["wt_hidropati"], "Mutant": biyo_res["mut_hidropati"], "Fark": biyo_res["hidropati_farki_KD"]},
        {"Parametre": f"Ortalama Yan Zincir Yükü (pH {ph_degeri})", "Referans": biyo_res["wt_net_yuk"], "Mutant": biyo_res["mut_net_yuk"], "Fark": biyo_res["net_yuk_farki"]},
    ])
    st.dataframe(detay_tablo, use_container_width=True)
    st.info(f"**Bilimsel Yorum:** {biyo_res['bilimsel_uyari']} (Not: Histidin pKa = 6.00 olduğu için pH 7.4'te net yükü yalnızca +0.038'dir.)")

# ==============================================================================
# SEKME 5: 3B PROTEİN GÖRÜNTÜLEME (ZİNCİR İZOLASYONU, SIFTS, SASA/RSA, ALPHAFOLD)
# ==============================================================================
with sekmeler[4]:
    st.subheader("3B Protein Yapısı, Zincir İzolasyonu, SIFTS Eşleştirmesi ve SASA/RSA Analizi")
    c3_1, c3_2, c3_3, c3_4 = st.columns(4)
    pdb_3d = c3_1.text_input("RCSB PDB Kodu:", value="1EMA")
    zincir_3d = c3_2.text_input("Hedef Zincir:", value="A")
    poz_3d = c3_3.number_input("Kalıntı Pozisyonu:", min_value=1, max_value=5000, value=65)
    uniprot_af = c3_4.text_input("UniProt (SIFTS & AlphaFold):", value="P42212")

    if st.button("🔬 3B Yapıyı Doğrula, SASA/RSA Hesapla ve Görüntüle", type="primary"):
        with st.spinner("RCSB PDB, PDBe SIFTS ve AlphaFold DB sorgulanıyor..."):
            meta_3d = pdb_ustveri_al(pdb_3d)
            yapi_3d = pdb_zincir_ve_kalinti_analiz(pdb_3d, zincir_3d, int(poz_3d))
            sifts_3d = pdbe_sifts_uniprot_eslestir(pdb_3d, zincir_3d, int(poz_3d))
            af_3d = alphafold_guven_al(uniprot_af, int(poz_3d))
            st.session_state.son_yapi_sonucu = yapi_3d

            if yapi_3d["durum"] != "DOGRULANDI":
                st.error(yapi_3d["gerekce"])
            else:
                col_v1, col_v2 = st.columns([1.2, 1])
                with col_v1:
                    view = py3Dmol.view(width=520, height=380)
                    view.addModel(yapi_3d["pdb_text"], "pdb")
                    view.setBackgroundColor("#0f172a")
                    # Diğer zincirleri soluk gri yap, yalnızca doğrulanmış zinciri renklendir
                    view.setStyle({"cartoon": {"color": "#64748b", "opacity": 0.45}})
                    view.setStyle({"chain": yapi_3d["zincir"]}, {"cartoon": {"color": "spectrum", "opacity": 1.0}})
                    view.addStyle({"chain": yapi_3d["zincir"], "resi": int(poz_3d)}, {"stick": {"colorscheme": "redCarbon", "radius": 0.45}})
                    view.addLabel(
                        f"Zincir {yapi_3d['zincir']} | {yapi_3d['pdb_aa3']} {poz_3d}",
                        {"fontColor": "white", "backgroundColor": "#991b1b", "fontSize": 12},
                        {"chain": yapi_3d["zincir"], "resi": int(poz_3d)}
                    )
                    view.zoomTo({"chain": yapi_3d["zincir"], "resi": int(poz_3d)})
                    components.html(view._make_html(), height=400, width=540)
                with col_v2:
                    st.markdown(f"**Deneysel Yapı Kalitesi:** {meta_3d.get('yontem')} | Çözünürlük: {meta_3d.get('cozunurluk_A')} Å")
                    st.markdown(f"**Zincir Bilgisi:** Mevcut Zincirler = `{yapi_3d['mevcut_zincirler']}` (Seçili: `{yapi_3d['zincir']}`)")
                    st.markdown(f"**Shrake-Rupley SASA & Tien RSA:** {yapi_3d['erisim_sinifi']}")
                    st.markdown(f"**Eksik Kalıntı Sayısı (Zincir {yapi_3d['zincir']}):** {yapi_3d['eksik_kalinti_sayisi']}")
                    st.markdown(f"**PDBe SIFTS Eşleşmesi:** {sifts_3d.get('gerekce')}")
                    if af_3d.get("durum") == "DOGRULANDI":
                        st.markdown(f"**AlphaFold DB (Hesaplamalı Tahmin):** pLDDT = `{af_3d.get('plddt')}` — {af_3d.get('plddt_sinifi')}")
                    st.warning(yapi_3d["bilimsel_uyari"])

# ==============================================================================
# SEKME 6: DİZİSEL KANITLAR (MSA — NEFF, SHANNON ENTROPİSİ, KORUNMUŞLUK)
# ==============================================================================
with sekmeler[5]:
    st.subheader("Çoklu Dizi Hizalaması (MSA) ve Evrimsel Korunmuşluk Analizi")
    st.write("MSA derinliği kullanıcı beyanıyla girilmez; yalnızca gerçek FASTA hizalamasından **Neff**, **Shannon entropisi** ve **korunmuşluk skoru** hesaplanır.")
    ornek_msa = (
        ">Homo_sapiens_HBB\n"
        "MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLSTPDAVMGNPKVKAHGKKVLGAFSDGLAHLDNLKGTFATLSELHCDKLHVDPENFRLLGNVLVCVLAHHFGKEFTPPVQAAYQKVVAGVANALAHKYH\n"
        ">Pan_troglodytes_HBB\n"
        "MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLSTPDAVMGNPKVKAHGKKVLGAFSDGLAHLDNLKGTFATLSELHCDKLHVDPENFRLLGNVLVCVLAHHFGKEFTPPVQAAYQKVVAGVANALAHKYH\n"
        ">Mus_musculus_HBB\n"
        "MVHLTDAEKAAVSCLWGKVNSDEVGGEALGRLLVVYPWTQRYFDSFGDLSSASAIMGNPKVKAHGKKVINAFNDGLKHLDNLKGTFAHLSELHCDKLHVDPENFRLLGNMIVIVLGHHLGKDFTPAAQAAFQKVVAGVATALAHKYH\n"
        ">Gallus_gallus_HBB\n"
        "MVHWTAEEKQLITGLWGKVNVAECGAEALARLLIVYPWTQRFFASFGNLSSPTAILGNPMVRAHGKKVLTSFGDAVKNLDNIKNTFSQLSELHCDKLHVDPENFRLLGDILIIVLAAHFSKDFTPECQAAWQKLVRVVAHALARKYH"
    )
    msa_metin = st.text_area("Hizalanmış Homolog Diziler (FASTA Formatı):", value=ornek_msa, height=150)
    msa_poz = st.number_input("İncelenecek Hizalama Pozisyonu (1-indeksli):", min_value=1, max_value=5000, value=7)
    if st.button("📊 MSA Korunmuşluk ve Neff Hesapla"):
        msa_res = msa_analiz_et(msa_metin, int(msa_poz))
        if msa_res["durum"] != "DOGRULANDI":
            st.warning(f"Durum: {msa_res['durum']} — {msa_res['gerekce']}")
        else:
            c_m1, c_m2, c_m3, c_m4 = st.columns(4)
            c_m1.metric("Homolog Sayısı / Neff", f"{msa_res['homolog_sayisi']} / {msa_res['neff']}")
            c_m2.metric("Shannon Entropisi", f"{msa_res['shannon_entropi_bit']} bit")
            c_m3.metric("Korunmuşluk Skoru", f"{msa_res['korunmusluk_skoru']}")
            c_m4.metric("Kapsam / Gap Oranı", f"%{msa_res['kapsam_orani']*100:.1f} / %{msa_res['gap_orani']*100:.1f}")
            st.info(msa_res["gerekce"])

# ==============================================================================
# SEKME 7: DENEYSEL VERİ ARŞİVİ
# ==============================================================================
with sekmeler[6]:
    st.subheader("Deneysel Veri Arşivi ve Bütünlük Denetimi")
    df_mevcut = st.session_state.veri_havuzu
    denetim = deneysel_veri_seti_denetle(df_mevcut)
    d1, d2, d3, d4 = st.columns(4)
    d1.metric("Toplam Kayıt", denetim["toplam_kayit"])
    d2.metric("Gerçek Deneysel Kayıt", denetim["gercek_deneysel_kayit"])
    d3.metric("Sentetik Demo Kayıt", denetim["sentetik_kayit"])
    d4.metric("Benzersiz Model Protein", denetim["benzersiz_protein"])

    st.caption(f"Araştırma Ölçek Hedefleri: {denetim['hedef_10000_durumu']} | {denetim['hedef_30_protein_durumu']}")
    if not df_mevcut.empty:
        gosterim = df_mevcut.drop(columns=["_benzersiz_imza"], errors="ignore")
        st.dataframe(gosterim, use_container_width=True)
    else:
        st.info("Havuzda henüz kayıt bulunmuyor.")

# ==============================================================================
# SEKME 8: MODEL VALİDASYONU (VERİ SIZINTISIZ EĞİTİM / VALİDASYON / TEST)
# ==============================================================================
with sekmeler[7]:
    st.subheader("Protein Grubu Bazlı Veri Sızıntısız Model Eğitimi ve Validasyon")
    st.write("Sentetik demo verileri ve deneysel sonucu eksik kayıtlar otomatik olarak dışlanır. Veri protein grubuna göre **%60 Eğitim / %20 Validasyon / %20 Bağımsız Test** olarak bölünür.")

    denetim_ml = deneysel_veri_seti_denetle(st.session_state.veri_havuzu)
    gercek_df = denetim_ml.get("egitime_uygun_df", pd.DataFrame())

    if st.button("⚙️ Veri Sızıntısız Modeli Eğit ve Validasyon Eşiğini Belirle", type="primary"):
        if gercek_df.empty or "etiket" not in gercek_df.columns:
            st.error("Güvenilir model eğitimi için veri yetersiz (etiketli gerçek deneysel kayıt bulunamadı).")
        else:
            # Eksik biyokimyasal özellikleri gerçek formüllerle zenginleştir
            zengin_df = gercek_df.dropna(subset=["etiket"]).copy()
            for idx, r in zengin_df.iterrows():
                ayr = protein_mutasyon_notasyonu_ayristir(str(r["degisim"]))
                if ayr["gecerli"]:
                    b = biyokimyasal_degisim_analizi(ayr["wt_aa"], ayr["mut_aa"])
                    if b["gecerli"]:
                        zengin_df.loc[idx, "grantham_uzakligi"] = b["grantham_uzakligi"]
                        zengin_df.loc[idx, "blosum62_skoru"] = b["blosum62_skoru"]
                        zengin_df.loc[idx, "yan_zincir_hacim_farki_A3"] = b["yan_zincir_hacim_farki_A3"]
                        zengin_df.loc[idx, "hidropati_farki_KD"] = b["hidropati_farki_KD"]
                        zengin_df.loc[idx, "net_yuk_farki"] = b["net_yuk_farki"]

            bolme = protein_gruplu_veri_bol(zengin_df, grup_sutunu="uniprot_acc", etiket_sutunu="etiket")
            if not bolme["basarili"]:
                st.error(bolme["hata"])
            else:
                egitim_res = yorumlanabilir_model_egit(
                    bolme["train"], bolme["val"], bolme["test"],
                    OZELLIK_SUTUNLARI, etiket_sutunu="etiket", grup_sutunu="uniprot_acc"
                )
                if not egitim_res["basarili"]:
                    st.error(egitim_res["hata"])
                else:
                    esik_res = validasyondan_esik_belirle(egitim_res["y_val"], egitim_res["p_val"])
                    st.session_state.son_model_sonucu = {
                        "bolme": bolme,
                        "egitim": egitim_res,
                        "esik": esik_res
                    }

    if st.session_state.son_model_sonucu:
        ms = st.session_state.son_model_sonucu
        b_info = ms["bolme"]
        e_info = ms["egitim"]
        t_info = ms["esik"]
        st.success(
            f"Model Sürümü: `{e_info['model_surumu']}` | Protein Sızıntısı: `{b_info['protein_sizintisi_var_mi']}` | "
            f"Validasyon Optimal Eşiği: `{t_info['optimal_esik']}` (Youden J = {t_info['youden_j']})"
        )
        st.markdown(f"**Eğitim Proteinleri (%60):** `{b_info['egitim_gruplari']}`")
        st.markdown(f"**Validasyon Proteinleri (%20):** `{b_info['validasyon_gruplari']}`")
        st.markdown(f"**Bağımsız Test Proteinleri (%20):** `{b_info['test_gruplari']}`")
        st.json({"Öğrenilen Lojistik Regresyon Katsayıları": e_info["katsayilar"], "GroupKFold CV ROC-AUC": e_info["cv_roc_auc_ortalama"]})
        st.warning(e_info["sinirlamalar"])

# ==============================================================================
# SEKME 9: İSTATİSTİKSEL ANALİZ VE ABLASYON ÇALIŞMASI
# ==============================================================================
with sekmeler[8]:
    st.subheader("Bağımsız Test Kümesi İstatistikleri ve Modül Ablasyon Analizi")
    if not st.session_state.son_model_sonucu:
        st.info("İstatistiksel değerlendirme için önce '8. Model Validasyonu' sekmesinde veri sızıntısız modeli eğitin.")
    else:
        ms = st.session_state.son_model_sonucu
        e_info = ms["egitim"]
        t_info = ms["esik"]
        df_test = ms["bolme"]["test"]

        met_test = tam_siniflandirma_metrikleri(
            e_info["y_test"], e_info["p_test"], t_info["optimal_esik"],
            gruplar=df_test["uniprot_acc"].values
        )
        st.markdown("**Bağımsız Test Kümesi Performans ve Kalibrasyon Metrikleri**")
        st.dataframe(pd.DataFrame([met_test]), use_container_width=True)

        abl = ablasyon_analizi_calistir(
            ms["bolme"]["train"], ms["bolme"]["val"], df_test,
            etiket_sutunu="etiket", grup_sutunu="uniprot_acc"
        )
        st.markdown("**Modül Ablasyon Karşılaştırması (Aynı Bağımsız Test Kümesi Üzerinde)**")
        st.dataframe(abl["ablasyon_tablosu"], use_container_width=True)
        if abl["temel_vs_tam_mcnemar"]:
            st.info(f"**Eşleştirilmiş McNemar Testi (Temel Model vs Tam GENOFEN):** {abl['temel_vs_tam_mcnemar']['yorum']}")

# ==============================================================================
# SEKME 10: BİLİMSEL KAYNAKÇA
# ==============================================================================
with sekmeler[9]:
    st.subheader("Hakemli Akademik Kaynaklar ve Doğrulanmış Veritabanı Servisleri")
    for ref in AKADEMIK_KAYNAKCA:
        st.markdown(f"- {ref}")

# ==============================================================================
# SEKME 11: RAPOR OLUŞTURMA (PDF, EXCEL, CSV — TEKRAR İÇE AKTARILABİLİR)
# ==============================================================================
with sekmeler[10]:
    st.subheader("Bilimsel Rapor ve Tekrar İçe Aktarılabilir Veri Dışa Aktarımı")
    df_rap = st.session_state.veri_havuzu.drop(columns=["_benzersiz_imza"], errors="ignore")
    if df_rap.empty:
        st.warning("Rapor oluşturmak için veri havuzunda en az 1 kayıt bulunmalıdır.")
    else:
        col_r1, col_r2, col_r3 = st.columns(3)
        with col_r1:
            csv_data = df_rap.to_csv(index=False).encode("utf-8")
            st.download_button("📥 CSV İndir (Tekrar Yüklenebilir)", data=csv_data, file_name="genofen_v22_veri_seti.csv", mime="text/csv", use_container_width=True)
        with col_r2:
            xlsx_data = excel_rapor_uret(df_rap)
            st.download_button("📊 Excel (.xlsx) İndir", data=xlsx_data, file_name="genofen_v22_rapor.xlsx", mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet", use_container_width=True)
        with col_r3:
            pdf_data = bilimsel_pdf_rapor_uret(
                df_rap,
                kapi_ozeti=st.session_state.son_kapi_sonucu,
                biyo_ozeti=st.session_state.son_biyo_sonucu,
                yapi_ozeti=st.session_state.son_yapi_sonucu
            )
            st.download_button("📄 Bilimsel PDF Raporu İndir (Türkçe Uyumlu)", data=pdf_data, file_name="GENOFEN_GUVEN_V22_Rapor.pdf", mime="application/pdf", use_container_width=True)

# ==============================================================================
# SEKME 12: SİSTEM DENETİMİ
# ==============================================================================
with sekmeler[11]:
    st.subheader("Sistem Mimarisi, Versiyon ve Bilimsel Etik Denetimi")
    denetim_listesi = [
        {"Bileşen": "Yazılım Sürümü", "Durum": YAZILIM_SURUMU},
        {"Bileşen": "Veri Sızıntısı Koruması", "Durum": "Aktif (GroupShuffleSplit + GroupKFold — Protein Bazlı)"},
        {"Bileşen": "Sentetik / Gerçek Veri İzolasyonu", "Durum": "Aktif (SENTETIK_DEMO kayıtları eğitimden dışlanır)"},
        {"Bileşen": "Biyogüvenlik Filtresi", "Durum": "Aktif (Patojenite, toksisite, virülans ve AMR optimizasyonu engelli)"},
        {"Bileşen": "PDF Raporlama Motoru", "Durum": "Aktif (Unicode TTF font, vektör çizimsiz, tekrar içe aktarılabilir tablo)"},
    ]
    st.dataframe(pd.DataFrame(denetim_listesi), use_container_width=True)
