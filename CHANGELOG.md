# CHANGELOG — GENOFEN-GÜVEN

## [V22.0] - 2026-12-05
### Giderilen Kritik Bilimsel ve Yazılımsal Hatalar (25/25)
1. Eğitim verisi üzerinde test edilme hatası giderildi; protein grubu bazlı (`GroupShuffleSplit`) %60 Eğitim / %20 Validasyon / %20 Bağımsız Test ayrımı eklendi.
2. ROC Youden J optimal karar eşiğinin eğitim verisinden hesaplanması kaldırıldı; yalnızca validasyon kümesinden belirlenmesi sağlandı.
3. Sentetik verilerin gerçek deneysel verilerle karıştırılması engellendi (`GERCEK_DENEYSEL` ve `SENTETIK_DEMO` hem kodda hem veritabanında ayrıldı).
4. Çok zincirli PDB yapılarında zincirlerin birbirine karışması önlendi; zincir bazlı izolasyon eklendi.
5. PDBe SIFTS API üzerinden PDB zincir/kalıntı numarası ile UniProt erişim numarası ve pozisyon eşleşmesi doğrulandı.
6. Mutasyon öncesi yabanıl tip (WT) amino asidin UniProt referans dizisinden kontrol edilmesi (G5 Kapısı) zorunlu kılındı.
7. Mutasyon notasyonu içindeki pozisyon ile kullanıcı pozisyon girdisinin karşılaştırılması eklendi.
8. Doğrulanmamış kullanıcı beyanlı MSA derinliği ve varsayılan `150` değeri kaldırıldı; gerçek FASTA MSA üzerinden Neff ve Shannon entropisi hesabı eklendi.
9. 3B yapı analizinde yalnızca C-alfa komşuluk sayısına dayalı tahmin kaldırıldı; Shrake-Rupley SASA, Tien (2013) RSA ve Kabsch-Sander (1983) DSSP ikincil yapı sınıflandırması eklendi.
10. Keyfî 0.30 / 0.65 / 1.00 amino asit skorları kaldırıldı; Grantham (1974) uzaklığı ve BLOSUM62 matrisi eklendi.
11. Histidin'in her pH'de +1 yüklü kabul edilmesi hatası giderildi; Henderson-Hasselbalch denklemi ile pH bağımlı net yük hesabı eklendi.
12. Molekül kütlesi, peptit bağı içi kalıntı kütlesi (-18.015 Da) ve Zamyatnin yan zincir hacmi (Å³) birbirinden ayrıldı.
13. McNemar testine Exact Binom (n < 25) ve Edwards düzeltmeli Ki-Kare (n >= 25) p-değeri hesabı eklendi.
14. NCBI bağlantı hatalarının kalıcı geçersiz kayıt olarak önbelleğe yazılması engellendi (`BAGLANTI_HATASI` durumu ayrıldı).
15. Supabase bağlantı ve yazma hatalarının gizlenmesi kaldırıldı; şeffaf hata raporlaması eklendi.
16. SHA-256 içerik özeti (`unique_hash`) ile hem uygulama hem veritabanı düzeyinde mükerrer kayıt engeli eklendi.
17. Yüklenen CSV, Excel ve PDF dosyaları için zorunlu sütun ve veri tipi doğrulaması eklendi.
18. Boş, tek sınıflı veya yetersiz veri setlerinde çökme koruması eklendi.
19. PDF raporlarında Unicode TTF font (`DejaVuSans`) ve A4 yatay dinamik tablo genişliğiyle Türkçe karakter ve taşma sorunları çözüldü.
20. Üretilen PDF raporlarının tekrar sisteme hatasız yüklenebilmesi (gidiş-dönüş uyumluluğu) sağlandı.
21. Dosya baytlarının SHA-256 özeti oturumda tutularak Streamlit yeniden çalıştırmalarında (rerun) mükerrer yükleme engellendi.
22. Deneysel sonucu olmayan adaylara zorunlu etiket atanması kaldırıldı.
23. Model sürümü (`GENOFEN-LR-v22.0-interpret`), eğitim tarihi, lisans ve metodolojik sınırlamalar açıkça raporlandı.
24. Örnek/sentetik demo modu gerçek araştırma verilerinden görsel ve algoritmik olarak ayrıldı.
25. Kanıt kapısından geçemeyen kayıtların biyolojik olarak işlevsiz sayılması kaldırıldı; 8 boyutlu bağımsız değerlendirme profiline geçildi.
