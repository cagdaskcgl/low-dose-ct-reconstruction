import os
import re
import subprocess
import traceback
import streamlit as st
from crewai import Task, Crew, Process
from run_agents import planner_agent, coder_agent, tester_agent, reporter_agent

st.set_page_config(page_title="Low-Dose CT MATLAB Ajan Ekibi", layout="wide")
st.title("Low-Dose CT — 4 Ajanlı MATLAB Kontrol Merkezi")
st.caption("Yerel Ollama (matlab-agent-14b) + Canlı MATLAB R2025b Orkestratörü")

col1, col2 = st.columns([3, 1])
with col1:
    target_filename = st.text_input("Oluşturulacak MATLAB Dosya Adı:", value="module_b_fbp_main.m")
with col2:
    open_gui = st.checkbox("MATLAB Penceresini Ekranda Aç", value=True)

prompt = st.text_area(
    "Ajan Ekibine Görev Ver:",
    height=130,
    placeholder="Örnek: Hann, Hamming ve Cosine filtrelerini karşılaştıran FBP kodunu yaz, PSNR/SSIM hesapla ve 300 DPI karanlık tema grafik çiz."
)

def extract_and_save_matlab(text_list, filename):
    """Sadece gerçek MATLAB kod bloklarını ayıklar, JSON/Markdown artıklarını temizler ve .m dosyasına yazar."""
    if not filename.endswith(".m"):
        filename += ".m"
    
    combined = "\n".join(str(t) for t in text_list)
    
    # 1. Katman: SADECE ```matlab ile başlayan blokları yakala (```json bloklarını dışla)
    matches = re.findall(r"```matlab\s*\n(.*?)```", combined, re.DOTALL | re.IGNORECASE)
    
    # 2. Katman: Eğer model ```matlab etiketi koymayı unuttuysa, etiket olmayan bloklardan JSON olmayanı seç
    if not matches:
        raw_blocks = re.findall(r"```\s*\n(.*?)```", combined, re.DOTALL)
        matches = [b for b in raw_blocks if not b.strip().startswith(("{", "[", "json"))]

    if matches:
        # En uzun kod bloğunu al
        code = max(matches, key=len).strip()
        
        # 3. Katman: Başta sızmış olabilecek 'json' veya 'matlab' kelimelerini temizle
        code = re.sub(r"^(?:json|matlab)\s*\n", "", code, flags=re.IGNORECASE).strip()
        
        # Geçerli MATLAB komutu içeriyorsa kaydet (JSON objesi değilse)
        if not code.startswith("{") and len(code) > 20:
            with open(filename, "w", encoding="utf-8") as f:
                f.write(code + "\n")
            return True, filename
            
    return False, filename

if st.button("4 Ajanı Çalıştır", type="primary"):
    if not prompt.strip():
        st.warning("Lütfen bir görev yazın.")
    else:
        with st.status("4 Ajan senkronize çalışıyor (Planlama → Kodlama → MATLAB Test → Rapor)...", expanded=True) as status:
            try:
                t1 = Task(
                    description=f"Kullanıcı isteği: {prompt}\nProje planına göre teknik uygulama adımlarını çıkar.",
                    expected_output="Net teknik uygulama planı.",
                    agent=planner_agent
                )
                t2 = Task(
                    description=(
                        f"Planlama liderinin adımlarına göre '{target_filename}' için eksiksiz MATLAB kodunu yaz.\n"
                        "ZORUNLU KURALLAR VE YASAKLAR (ASLA İHLAL ETME):\n"
                        "1. NO PLACEHOLDERS: Asla '% placeholder', taslak kod veya 'rameradon' gibi hayali fonksiyonlar yazma; tüm matematiği eksiksiz kodla.\n"
                        "2. STANDALONE SCRIPT: Dosya 'function' ile BAŞLAMAMALI. Doğrudan 'clear; clc; close all;' ile başlayan bağımsız bir script olmalı ve tüm yerel yardımcı fonksiyonlar (function ... end) EN ALTTA yer almalı.\n"
                        "3. VALID MATLAB SIGNATURES: radon() fonksiyonunu mutlaka (görüntü, açılar) şeklinde iki argümanla çağır; özel FFT filtrelemesinde iradon(..., 'linear', 'none', 1.0, N) kullan.\n"
                        "4. PURE CODE OUTPUT: Kodu mutlaka ```matlab ... ``` bloğu içinde ver; bloğun içine kesinlikle JSON veya sohbet metni karıştırma.\n"
                        "5. ETHICS DISCLAIMER: Kodun en başına yorum olarak 'This work is not a medical device and may not be used for diagnosis.' ekle."
                    ),
                    expected_output="Tüm kurallara uyan, hatasız çalışan tam MATLAB kodu.",
                    agent=coder_agent
                )
                t3 = Task(
                    description=f"'{target_filename}' dosyasını run_matlab_command ile MATLAB üzerinde test et ve hataları/çıktıları kontrol et.",
                    expected_output="MATLAB konsol çıktısı ve doğrulama sonucu.",
                    agent=tester_agent
                )
                t4 = Task(
                    description="Yapılan işlemleri, MATLAB çıktısını ve sonuçları maddeler halinde Türkçe özetle.",
                    expected_output="Türkçe final raporu.",
                    agent=reporter_agent
                )

                crew = Crew(
                    agents=[planner_agent, coder_agent, tester_agent, reporter_agent],
                    tasks=[t1, t2, t3, t4],
                    process=Process.sequential,
                    verbose=True
                )
                result = crew.kickoff()

                # Kod bloğunu ajan çıktılarından yakala ve kalıcı olarak diske kaydet
                saved, saved_path = extract_and_save_matlab([t2.output, result], target_filename)

                status.update(label="Tüm Ajanlar Görevini Tamamladı!", state="complete", expanded=False)

                if saved:
                    st.success(f"Kalıcı MATLAB dosyası oluşturuldu: `{os.path.abspath(saved_path)}`")
                else:
                    st.info(f"Yeni blok ayıklanmadı, mevcut `{saved_path}` dosyası çalıştırılıyor...")

                if open_gui and os.path.exists(saved_path):
                    st.info("MATLAB R2025b masaüstü penceresi ekranda açılıyor...")
                    subprocess.Popen(f'start "" matlab -nosplash -r "run(\'{saved_path}\')"', shell=True)

                st.subheader("Final Rapor")
                st.markdown(str(result))

            except Exception:
                status.update(label="Çalıştırma Sırasında Hata Oluştu", state="error", expanded=True)
                st.error("Hata Detayı:")
                st.code(traceback.format_exc())