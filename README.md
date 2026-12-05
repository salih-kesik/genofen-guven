# GENOFEN-GÜVEN V22.0 — Bilimsel Mutasyon Analizi ve Güvenilirlik Platformu

**TÜBİTAK 2204-A Lise Öğrencileri Araştırma Projeleri Yarışması Sürümü**

## 1. Proje Amacı
GENOFEN-GÜVEN, genetik değişimlerin protein fizikokimyasal özellikleri ve işlevleri üzerindeki olası etkilerini bilgisayar ortamında incelemek, bunların fenotiple ilişkisini doğrulanabilir bilimsel kanıtlar çerçevesinde değerlendirmek ve tahminlerin güvenilirliğini bağımsız test verileriyle ölçmek amacıyla geliştirilmiştir.

## 2. Mimari Yapı
- `app.py`: 12 sekmeli Türkçe bilimsel araştırma arayüzü
- `modules/taxonomy.py`: NCBI Taxonomy E-utilities doğrulaması (bağlantı hatası korumalı)
- `modules/reference_validation.py`: Sekiz Kanıt Kapısı (G1–G8) orkestratörü
- `modules/sequence_analysis.py`: DNA, CDS, mRNA, kodon, translasyon, nokta ve indel mutasyon sınıflandırması
- `modules/biochemistry.py`: 20 amino asit biyokimyası, Henderson–Hasselbalch pH yükü, Grantham, BLOSUM62, pI
- `modules/structure_analysis.py`: RCSB PDB, PDBe SIFTS, AlphaFold pLDDT, Shrake–Rupley SASA, Tien RSA, Kabsch–Sander DSSP
- `modules/conservation.py`: Gerçek FASTA çoklu dizi hizalamasından Neff, Shannon entropisi ve korunmuşluk
- `modules/experimental_evidence.py`: Europe PMC, PubMed, MaveDB doğrulaması ve sentetik/gerçek veri ayrımı
- `modules/prediction.py`: Protein grubu bazlı (%60/%20/%20) veri sızıntısız Lojistik Regresyon ve GroupKFold
- `modules/calibration.py`: Validasyon setinden ROC Youden J eşik seçimi ve 8 boyutlu GENOFEN-GÜVEN profili
- `modules/statistics.py`: MCC, Brier, ROC-AUC, PR-AUC, Exact/Asymptotic McNemar testi, küme bootstrap %95 GA, Ablasyon
- `modules/data_validation.py`: Şema/tip doğrulaması, SHA-256 mükerrer engeli, gidiş-dönüş PDF/Excel/CSV okuma
- `modules/reporting.py`: Unicode TTF Türkçe PDF ve çok sekmeli Excel rapor üretimi
- `modules/security.py`: Biyogüvenlik filtresi ve gizli anahtar maskeleme
- `database/supabase_manager.py`: Şeffaf hata bildirimli Supabase bulut veritabanı yöneticisi
- `migrations/001_v22_schema_and_rls.sql`: Gerçek ve sentetik verileri ayıran PostgreSQL şeması ve RLS kuralları
- `tests/test_genofen_v22.py`: 24 senaryolu otomatik birim ve entegrasyon test paketi
