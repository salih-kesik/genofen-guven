"""
GENOFEN-GÜVEN V23.0 — AŞAMA 1 OTOMATİK YAZILIM VE BİLİMSEL DOĞRULAMA TESTLERİ.
Kapsam:
- Bölüm 4: V22.0 gömülü veri setinin gerçek sayısal denetimi (18 kayıt, 6 protein)
- Bölüm 23: Çok katmanlı biyogüvenlik sistemi (P00552 AMR çıkarımı, toplu yükleme süzgeci, belirsiz kayıt dışlama)
- Bölüm 24: Modül sürüm, SHA-256 bütünlük, güvenli dosya yolu ve kullanıcı verisi koruma sistemi
- Bölüm 25: Ortak API istemcisi (11 hata/durum sınıfı, TTL önbellek) ve NCBI Taxonomy birleşmiş/silinmiş TaxId denetimi
"""
import io
import json
import os
import socket
import tempfile
import time
import unittest
import urllib.error
from unittest.mock import patch
import pandas as pd

from modules.module_loader import (
    GENOFEN_CODE_VERSION,
    dosya_sha256_hesapla,
    guvenli_dosya_yolu_dogrula,
    modul_butunluk_denetle,
    guvenli_modul_guncelle,
)
from modules.security import (
    GÜVENLİ_MODEL_PROTEİNLER,
    KISITLI_VEYA_KAPSAM_DISI_KAYITLAR,
    biyogüvenlik_denetimi,
    kapsamli_biyogüvenlik_denetimi,
    toplu_veri_biyogüvenlik_denetimi,
)
from modules.api_client import (
    bilimsel_api_istegi,
    ttl_onbellek_oku,
    ttl_onbellek_yaz,
)
from modules.taxonomy import ncbi_takson_dogrula


class TestV23Phase1Foundation(unittest.TestCase):

    # --- BÖLÜM 4: V22.0 GÖMÜLÜ VERİ SETİ DOĞRULAMASI ---
    def test_01_v22_gomulu_veri_seti_sayisal_dogrulama(self):
        """Bölüm 4: Gömülü veri setinde tam olarak 18 kayıt ve 6 benzersiz protein bulunduğunu doğrular."""
        df = pd.read_csv("datasets/experimental/kurate_literatur_referans_seti.csv")
        self.assertEqual(len(df), 18)
        self.assertEqual(df["uniprot_acc"].nunique(), 6)
        self.assertLess(len(df), 10000)

    # --- BÖLÜM 24: MODÜL BÜTÜNLÜK, SHA-256 VE GÜVENLİ KURULUM ---
    def test_02_sha256_ozet_dogrulugu(self):
        """Bölüm 24: Dosya içeriğinin SHA-256 özetinin deterministik hesaplandığını denetler."""
        h1 = dosya_sha256_hesapla("GENOFEN_V23_TEST")
        h2 = dosya_sha256_hesapla("GENOFEN_V23_TEST")
        h3 = dosya_sha256_hesapla("GENOFEN_V22_TEST")
        self.assertEqual(h1, h2)
        self.assertNotEqual(h1, h3)
        self.assertEqual(len(h1), 64)

    def test_03_guvenli_dosya_yolu_path_traversal_engeli(self):
        """Bölüm 24: Path traversal (../) ve null byte içeren dosya yollarının engellendiğini doğrular."""
        ok1, _ = guvenli_dosya_yolu_dogrula("../../etc/passwd", ".")
        ok2, _ = guvenli_dosya_yolu_dogrula("modules/test\x00.py", ".")
        ok3, _ = guvenli_dosya_yolu_dogrula("modules/security.py", ".")
        self.assertFalse(ok1)
        self.assertFalse(ok2)
        self.assertTrue(ok3)

    def test_04_modul_butunluk_eksik_ve_eski_surum_tespiti(self):
        """Bölüm 24: Eksik modülleri ve SHA-256 özeti uyuşmayan eski modülleri tespit eder."""
        with tempfile.TemporaryDirectory() as tmpdir:
            mod_path = os.path.join(tmpdir, "modules")
            os.makedirs(mod_path, exist_ok=True)
            with open(os.path.join(mod_path, "ornek.py"), "w", encoding="utf-8") as f:
                f.write("# Eski surum V22")
            manifest = {
                "modules/ornek.py": {"version": "23.0.0", "content": "# Yeni surum V23"},
                "modules/eksik.py": {"version": "23.0.0", "content": "# Eksik dosya"},
            }
            denetim = modul_butunluk_denetle(manifest, proje_kok_dizini=tmpdir)
            self.assertFalse(denetim["hepsi_guncel_mi"])
            self.assertEqual(denetim["eski_veya_uyusmayan_sayisi"], 1)
            self.assertEqual(denetim["eksik_modul_sayisi"], 1)

    def test_05_guvenli_guncelleme_yedekleme_ve_kullanici_verisi_koruma(self):
        """Bölüm 24: Eski modülü yedekleyerek güncellerken kullanıcı veri dosyalarını (datasets/) silmez."""
        with tempfile.TemporaryDirectory() as tmpdir:
            os.makedirs(os.path.join(tmpdir, "modules"), exist_ok=True)
            os.makedirs(os.path.join(tmpdir, "datasets/experimental"), exist_ok=True)
            kod_dosyasi = os.path.join(tmpdir, "modules/test_mod.py")
            veri_dosyasi = os.path.join(tmpdir, "datasets/experimental/kullanici_ozel.csv")
            with open(kod_dosyasi, "w", encoding="utf-8") as f:
                f.write("SURUM = 22")
            with open(veri_dosyasi, "w", encoding="utf-8") as f:
                f.write("KULLANICI_OZEL_VERISI_SILINMEMELI")

            manifest = {
                "modules/test_mod.py": {"version": "23.0.0", "content": "SURUM = 23"},
                "datasets/experimental/kullanici_ozel.csv": {"version": "23.0.0", "content": "VARSAYILAN_VERI"},
            }
            res = guvenli_modul_guncelle(manifest, proje_kok_dizini=tmpdir)
            self.assertTrue(res["basarili"])
            self.assertIn("modules/test_mod.py", res["guncellenen_dosyalar"])
            self.assertIn("datasets/experimental/kullanici_ozel.csv", res["korunan_kullanici_dosyalari"])
            self.assertEqual(len(res["olusturulan_yedekler"]), 1)

            with open(kod_dosyasi, "r", encoding="utf-8") as f:
                self.assertEqual(f.read(), "SURUM = 23")
            with open(veri_dosyasi, "r", encoding="utf-8") as f:
                self.assertEqual(f.read(), "KULLANICI_OZEL_VERISI_SILINMEMELI")

    # --- BÖLÜM 23: ÇOK KATMANLI BİYOGÜVENLİK SİSTEMİ ---
    def test_06_p00552_amr_proteini_guvenli_listeden_cikarildi(self):
        """Bölüm 23: V22.0'da güvenli listede olan P00552 (AMR enzimi) V23.0'da reddedilmelidir."""
        self.assertNotIn("P00552", GÜVENLİ_MODEL_PROTEİNLER)
        self.assertIn("P00552", KISITLI_VEYA_KAPSAM_DISI_KAYITLAR)
        res = kapsamli_biyogüvenlik_denetimi(uniprot_acc="P00552", tax_id="562", gen_adi="aphA")
        self.assertFalse(res["izin_verildi"])
        self.assertEqual(res["risk_kategorisi"], "AMR_VEYA_PATOJEN_PROTEIN")

    def test_07_tem1_beta_laktamaz_ve_sars_cov2_spike_engeli(self):
        """Bölüm 23: TEM-1 (1BTL/blaTEM) ve SARS-CoV-2 Spike (6VSB/2697049) analiz dışı bırakılır."""
        r1 = kapsamli_biyogüvenlik_denetimi(uniprot_acc="P62593", pdb_kodu="1BTL", gen_adi="blaTEM-1")
        r2 = kapsamli_biyogüvenlik_denetimi(uniprot_acc="P0DTC2", tax_id="2697049", pdb_kodu="6VSB")
        self.assertFalse(r1["izin_verildi"])
        self.assertFalse(r2["izin_verildi"])

    def test_08_belirsiz_kayitlarin_varsayilan_olarak_dislanmasi(self):
        """Bölüm 23: Biyogüvenlik açısından belirsiz (kimliği doğrulanmamış) kayıtlar varsayılan olarak dışlanır."""
        r_bos = kapsamli_biyogüvenlik_denetimi(uniprot_acc="", tax_id="")
        r_bilinmeyen = kapsamli_biyogüvenlik_denetimi(uniprot_acc="Q99999", tax_id="88888")
        self.assertFalse(r_bos["izin_verildi"])
        self.assertFalse(r_bilinmeyen["izin_verildi"])
        self.assertEqual(r_bilinmeyen["durum"], "BELIRSIZ_KAYIT_VARSAYILAN_DISLAMA")

    def test_09_onayli_guvenli_model_protein_kabul_ve_takson_celiskisi(self):
        """Bölüm 23: Onaylı güvenli model (P42212 / GFP) doğru taksonla (6100) kabul edilir, yanlış taksonla reddedilir."""
        r_ok = kapsamli_biyogüvenlik_denetimi(uniprot_acc="P42212", tax_id="6100", gen_adi="GFP", pdb_kodu="1EMA")
        r_celiski = kapsamli_biyogüvenlik_denetimi(uniprot_acc="P42212", tax_id="9606", gen_adi="GFP")
        self.assertTrue(r_ok["izin_verildi"])
        self.assertFalse(r_celiski["izin_verildi"])
        self.assertEqual(r_celiski["durum"], "CELISKILI_TAKSON_MODEL")

    def test_10_toplu_veri_yukleme_biyogüvenlik_suzgeci(self):
        """Bölüm 23: Toplu veri yüklemede AMR/patojen/belirsiz satırların biyogüvenlik kontrolünü atlaması engellenir."""
        df_karisik = pd.DataFrame([
            {"kayit_id": "SAFE_1", "uniprot_acc": "P68871", "tax_id": "9606", "gen_adi": "HBB", "pdb_kodu": "1HBB", "deney_turu": "Oksijen bağlanma"},
            {"kayit_id": "AMR_1", "uniprot_acc": "P00552", "tax_id": "562", "gen_adi": "aphA", "pdb_kodu": "1ND4", "deney_turu": "Antibiyotik direnci"},
            {"kayit_id": "VIR_1", "uniprot_acc": "P0DTC2", "tax_id": "2697049", "gen_adi": "S", "pdb_kodu": "6VSB", "deney_turu": "Bağışıklıktan kaçış"},
            {"kayit_id": " UNK_1", "uniprot_acc": "", "tax_id": "", "gen_adi": "X", "pdb_kodu": "", "deney_turu": "Bilinmiyor"},
        ])
        sonuc = toplu_veri_biyogüvenlik_denetimi(df_karisik)
        self.assertEqual(sonuc["onaylanan_sayisi"], 1)
        self.assertEqual(sonuc["reddedilen_sayisi"], 3)
        self.assertEqual(sonuc["gecerli_df"].iloc[0]["kayit_id"], "SAFE_1")

    # --- BÖLÜM 25: ORTAK API İSTEMCİSİ VE TTL ÖNBELLEK ---
    def test_11_api_http_404_429_500_ayrimi(self):
        """Bölüm 25: HTTP 404, HTTP 429 (hız sınırı) ve HTTP 503 (sunucu hatası) ayrı durum kodları üretir."""
        with patch("urllib.request.urlopen", side_effect=urllib.error.HTTPError("http://x", 404, "Not Found", {}, None)):
            r404 = bilimsel_api_istegi("http://x/404", servis_adi="TestAPI")
        with patch("urllib.request.urlopen", side_effect=urllib.error.HTTPError("http://x", 429, "Too Many Requests", {}, None)):
            r429 = bilimsel_api_istegi("http://x/429", servis_adi="TestAPI")
        with patch("urllib.request.urlopen", side_effect=urllib.error.HTTPError("http://x", 503, "Service Unavailable", {}, None)):
            r503 = bilimsel_api_istegi("http://x/503", servis_adi="TestAPI")

        self.assertEqual(r404["api_durumu"], "HTTP_404_BULUNAMADI")
        self.assertEqual(r429["api_durumu"], "HTTP_429_HIZ_SINIRI")
        self.assertEqual(r503["api_durumu"], "HTTP_5XX_SUNUCU_HATASI")

    def test_12_api_zaman_asimi_ve_baglanti_hatasi_ayrimi(self):
        """Bölüm 25: Zaman aşımı (ZAMAN_ASIMI) ile ağ kesintisi (BAGLANTI_HATASI) birbirinden ayrılır."""
        with patch("urllib.request.urlopen", side_effect=socket.timeout("timed out")):
            r_to = bilimsel_api_istegi("http://x/timeout", servis_adi="TestAPI")
        with patch("urllib.request.urlopen", side_effect=urllib.error.URLError("DNS failure")):
            r_conn = bilimsel_api_istegi("http://x/conn", servis_adi="TestAPI")

        self.assertEqual(r_to["api_durumu"], "ZAMAN_ASIMI")
        self.assertEqual(r_conn["api_durumu"], "BAGLANTI_HATASI")

    def test_13_api_gecersiz_json_gecersiz_xml_ve_bos_sonuc(self):
        """Bölüm 25: Bozuk JSON, bozuk XML, boş yanıt ve beklenmeyen veri şeması ayrı ayrı yakalanır."""
        class MockResp:
            def __init__(self, data: bytes): self._d = data
            def __enter__(self): return self
            def __exit__(self, *a): pass
            def read(self): return self._d

        with patch("urllib.request.urlopen", return_value=MockResp(b"{bozuk_json:")):
            r_json = bilimsel_api_istegi("http://x", beklenen_format="json")
        with patch("urllib.request.urlopen", return_value=MockResp(b"<bozuk_xml><unclosed>")):
            r_xml = bilimsel_api_istegi("http://x", beklenen_format="xml")
        with patch("urllib.request.urlopen", return_value=MockResp(b"   ")):
            r_bos = bilimsel_api_istegi("http://x", beklenen_format="json")
        with patch("urllib.request.urlopen", return_value=MockResp(b'{"yanlis_alan": 123}')):
            r_sema = bilimsel_api_istegi("http://x", beklenen_format="json", sema_dogrulayici=lambda d: "zorunlu_alan" in d)

        self.assertEqual(r_json["api_durumu"], "GECERSIZ_JSON")
        self.assertEqual(r_xml["api_durumu"], "GECERSIZ_XML")
        self.assertEqual(r_bos["api_durumu"], "BOS_SONUC")
        self.assertEqual(r_sema["api_durumu"], "BEKLENMEYEN_SEMA")

    def test_14_ttl_onbellek_suresi_dolma_ve_basarisiz_sorgu_kaydetmeme(self):
        """Bölüm 25: Başarısız sorgular önbelleğe kaydedilmez; süresi dolmuş (TTL) önbellek kayıtları reddedilir."""
        with tempfile.TemporaryDirectory() as tmpdir:
            cfile = os.path.join(tmpdir, "cache.json")
            # Başarısız sorgu yazılmamalı
            yazildi_mi = ttl_onbellek_yaz("K1", {"api_durumu": "BAGLANTI_HATASI"}, ttl_seconds=60, cache_dosyasi=cfile)
            self.assertFalse(yazildi_mi)

            # Başarılı sorgu TTL=-1 ile yazıldığında süresi dolmuş olarak dönmeli
            yazildi_ok = ttl_onbellek_yaz("K2", {"api_durumu": "BASARILI", "veri": {"x": 1}}, ttl_seconds=-10, cache_dosyasi=cfile)
            self.assertTrue(yazildi_ok)
            okunan = ttl_onbellek_oku("K2", cache_dosyasi=cfile)
            self.assertFalse(okunan["bulundu"])
            self.assertTrue(okunan["suresi_dolmus"])

    # --- BÖLÜM 25: NCBI TAXONOMY BİRLEŞMİŞ (MERGED) VE SİLİNMİŞ TAXID KONTROLÜ ---
    def test_15_ncbi_taxonomy_birlesmis_merged_taxid_tespiti(self):
        """Bölüm 25: Girilen TaxId ile NCBI'dan dönen birincil TaxId farklıysa birleşmiş kayıt olarak yakalanır."""
        merged_xml = b"""<?xml version="1.0" ?>
        <TaxaSet>
            <Taxon>
                <TaxId>562</TaxId>
                <ScientificName>Escherichia coli</ScientificName>
                <Rank>species</Rank>
                <AkaTaxIds><TaxId>83333</TaxId></AkaTaxIds>
            </Taxon>
        </TaxaSet>"""
        class MockResp:
            def __enter__(self): return self
            def __exit__(self, *a): pass
            def read(self): return merged_xml

        with patch("urllib.request.urlopen", return_value=MockResp()):
            res = ncbi_takson_dogrula("83333", cache_ttl=0)
        self.assertEqual(res["durum"], "CELISKILI_VERI")
        self.assertEqual(res["alt_durum"], "BIRLESMIS_VEYA_DEGISMIS_TAXID")
        self.assertTrue(res["taxid_degismis_mi"])
        self.assertEqual(res["girilen_tax_id"], "83333")
        self.assertEqual(res["donen_birincil_tax_id"], "562")

    def test_16_ncbi_taxonomy_silinmis_deleted_taxid_tespiti(self):
        """Bölüm 25: Silinmiş ve boş <TaxaSet/> döndüren TaxId kayıtları SILINMIS_VEYA_BULUNAMAYAN_TAXID olarak raporlanır."""
        deleted_xml = b"""<?xml version="1.0" ?><TaxaSet></TaxaSet>"""
        class MockResp:
            def __enter__(self): return self
            def __exit__(self, *a): pass
            def read(self): return deleted_xml

        with patch("urllib.request.urlopen", return_value=MockResp()):
            res = ncbi_takson_dogrula("11223344", cache_ttl=0)
        self.assertEqual(res["durum"], "CELISKILI_VERI")
        self.assertEqual(res["alt_durum"], "SILINMIS_VEYA_BULUNAMAYAN_TAXID")

    def test_17_ncbi_taxonomy_dogru_birincil_species_dogrulamasi(self):
        """Bölüm 25: Girilen TaxId == Dönen TaxId ve Rank == species olduğunda DOGRULANDI döner."""
        valid_xml = b"""<?xml version="1.0" ?>
        <TaxaSet>
            <Taxon>
                <TaxId>9606</TaxId>
                <ScientificName>Homo sapiens</ScientificName>
                <Rank>species</Rank>
                <LineageEx><Taxon><TaxId>9605</TaxId></Taxon></LineageEx>
            </Taxon>
        </TaxaSet>"""
        class MockResp:
            def __enter__(self): return self
            def __exit__(self, *a): pass
            def read(self): return valid_xml

        with patch("urllib.request.urlopen", return_value=MockResp()):
            res = ncbi_takson_dogrula("9606", cache_ttl=0)
        self.assertEqual(res["durum"], "DOGRULANDI")
        self.assertEqual(res["alt_durum"], "AKTIF_SPECIES_DOGRULANDI")
        self.assertFalse(res["taxid_degismis_mi"])
        self.assertEqual(res["donen_birincil_tax_id"], "9606")


if __name__ == "__main__":
    unittest.main(verbosity=2)
