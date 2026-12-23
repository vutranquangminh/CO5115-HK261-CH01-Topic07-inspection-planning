# **Set cover: chọn viewpoint**

TV2: Phạm Thành Đạt. Mã nguồn: setcover/ (greedy.py, ilp.py, instance.py, reduction.py), tests/test_setcover.py, setcover/study.py, configs/setcover_study.json.

Trạng thái: bản nháp. Mã setcover/ đã chạy được và có unit test. Mọi số liệu trên mesh L và U trong tab này là **sơ bộ**: ma trận Vis được sinh bằng hàm visibility tạm (setcover/standin_geometry.py: kiểm tra tại trọng tâm tam giác, che khuất duyệt vét cạn, mesh khối đùn tổng hợp), chưa dùng geometry/ của TV1. Thí nghiệm scaling dùng họ instance mặt tiền phẳng (disk cover) chỉ để đo thuật toán set cover, không phải hình học thật.

## **Vai trò trong pipeline**

Pha 1 nhận ma trận Vis từ geometry/ và trả về tập S gồm k viewpoint. Pha 2 (routing/ và tsp/) chỉ làm việc trên S, nên |S| quyết định kích thước bài toán TSP và chất lượng S ảnh hưởng trực tiếp đến độ dài tour. Hàm giao tiếp: set\_cover(Vis, areas, tau, method) theo chữ ký cố định của PLAN.md, Vis có kích thước (|F|, |V|), trả về danh sách chỉ số cột của Vis; method ∈ {greedy, lazy, incremental, ilp, lp}.

## **Định nghĩa bài toán**

Input:

* Tập viewpoint ứng viên V \= {v\_1, ..., v\_m} và tập tam giác của mesh F \= {f\_1, ..., f\_n}.
* Ma trận Vis kích thước m × n, Vis\[v\]\[f\] \= 1 khi tam giác f qua đủ bốn kiểm tra visibility từ v (định nghĩa ở tab TV1). Ký hiệu Vis(v) \= {f : Vis\[v\]\[f\] \= 1}.
* Diện tích a\_f \> 0 của mỗi tam giác.
* Ngưỡng coverage τ ∈ (0; 1\].

Tập phủ được F\_cov \= Vis(v\_1) ∪ ... ∪ Vis(v\_m) là các tam giác có ít nhất một ứng viên nhìn thấy, với diện tích A\_cov. Những tam giác không thuộc F\_cov không thể phủ bằng bất kỳ lựa chọn nào trong V; tỷ lệ A\_cov / A là chất lượng của bước sinh ứng viên (TV1), không phải của pha 1, nên τ được tính trên A\_cov và tỷ lệ A\_cov / A được báo riêng.

Với S ⊆ V, đặt Cov(S) \= ∪\_{v ∈ S} Vis(v) và c(S) \= Σ\_{f ∈ Cov(S)} a\_f.

Output: tập S ⊆ V.

Mục tiêu: tối thiểu |S|.

Ràng buộc: c(S) ≥ τ · A\_cov.

Đây là partial set cover có trọng số trên phần tử. Khi τ \= 100%, ràng buộc trở thành Cov(S) \= F\_cov và bài toán là set cover cổ điển: tập nền F\_cov, các tập con Vis(v), chi phí mỗi tập bằng 1; khi đó diện tích không còn vai trò và chỉ cần đếm theo số tam giác.

Bổ đề 1 (tính submodular). c là hàm đơn điệu và submodular: với A ⊆ B ⊆ V và v ∉ B, c(A ∪ {v}) − c(A) ≥ c(B ∪ {v}) − c(B). Chứng minh: vế trái là tổng diện tích các tam giác trong Vis(v) \\ Cov(A), vế phải là tổng trên Vis(v) \\ Cov(B), mà Cov(A) ⊆ Cov(B) nên tập thứ hai nằm trong tập thứ nhất. Hệ quả dùng cho lazy greedy: khi S lớn dần, lợi ích biên gain(v) \= c(S ∪ {v}) − c(S) của mỗi viewpoint chỉ giảm.

## **Độ khó**

Bản quyết định SC: cho Vis, a, τ và số nguyên k, có S với |S| ≤ k và c(S) ≥ τ · A\_cov hay không.

SC ∈ NP: chứng chỉ là S; kiểm tra bằng cách cộng diện tích các tam giác trong Cov(S), thời gian O(Σ\_{v ∈ S} |Vis(v)|).

Quy dẫn Vertex Cover ≤\_p SC (Karp, 1972). Cho đồ thị G \= (U, E) và số k. Dựng instance:

* mỗi cạnh e ∈ E là một "tam giác" với diện tích 1;
* mỗi đỉnh u ∈ U là một "viewpoint" với Vis(u) \= các cạnh kề u;
* τ \= 100%, giữ nguyên k.

Phép dựng tốn O(|U| \+ |E|). Nếu C là vertex cover cỡ k thì mỗi cạnh có ít nhất một đầu mút trong C, nên Cov(C) \= E và C là set cover cỡ k. Ngược lại, nếu S là set cover cỡ k thì mỗi cạnh nằm trong Vis(u) của một u ∈ S, tức có đầu mút trong S, nên S là vertex cover. Vertex Cover NP-đầy đủ nên SC với τ \= 100% NP-đầy đủ. Bài toán với τ bất kỳ chứa trường hợp τ \= 100% nên cũng NP-khó. Phép dựng được cài trong setcover/reduction.py; unit test test\_vertex\_cover\_reduction so kích thước vertex cover nhỏ nhất (vét cạn) với lời giải ILP của instance tương ứng trên 10 đồ thị ngẫu nhiên.

Hai lưu ý:

* Phép quy dẫn sinh ra ma trận Vis tùy ý, chưa chắc là ma trận visibility của một mesh thật. Bằng chứng rằng trường hợp hình học cũng khó là bài toán art gallery (đặt ít người canh nhất để nhìn thấy toàn bộ một đa giác), NP-khó ngay trong mặt phẳng (Lee và Lin, 1986).
* Về xấp xỉ: với set cover tổng quát, xấp xỉ trong tỷ lệ (1 − ε) ln n với mọi ε \> 0 là NP-khó (Dinur và Steurer, 2014); Feige (1998) đã chứng minh kết quả này dưới giả thiết mạnh hơn NP ⊄ DTIME(n^O(log log n)). Greedy đạt ln n \+ 1 (mục sau), nên về mặt bậc nó là tốt nhất có thể trong trường hợp xấu nhất.

## **Greedy và lazy greedy**

### **Greedy**

Mỗi vòng chọn viewpoint có lợi ích biên lớn nhất, hòa thì lấy chỉ số nhỏ nhất, cho tới khi đủ ngưỡng.

Thuật toán 1\. Greedy.

`GREEDY(Vis, a, τ):`
  `T ← τ · A_cov;  S ← ∅;  covered ← 0;  rem[f] ← a_f với f ∈ F_cov, 0 với f còn lại`
  `while covered < T:`
    `for each v: gain[v] ← Σ_{f ∈ Vis(v)} rem[f]`
    `v* ← argmax gain[v]  (hòa: chỉ số nhỏ nhất)`
    `S ← S ∪ {v*};  covered ← covered + gain[v*]`
    `for each f ∈ Vis(v*): rem[f] ← 0`
  `return S`

Bất biến: ở đầu mỗi vòng, rem\[f\] \= 0 đúng khi f ∈ Cov(S) hoặc f ∉ F\_cov, và covered \= c(S). Bất biến đúng lúc khởi tạo và được giữ vì gain\[v\*\] là đúng tổng diện tích các tam giác lần đầu được phủ.

Điều kiện dừng và tính đúng: vòng lặp dừng khi c(S) ≥ T, nên kết quả khả thi. Không thể xảy ra trường hợp mọi gain bằng 0 khi covered \< T: nếu mọi gain bằng 0 thì Cov(S) ⊇ F\_cov, tức covered \= A\_cov ≥ T. Mỗi vòng phủ thêm ít nhất một tam giác và thêm một viewpoint chưa chọn, nên số vòng k ≤ min(m, |F\_cov|).

Diện tích được lượng tử hóa thành số nguyên 64 bit (tổng A\_cov ứng với 2⁴⁰ đơn vị, mỗi tam giác ít nhất 1 đơn vị). Mọi phép cộng trừ khi đó là chính xác, nên ba cách cài bên dưới so sánh gain và phá hòa giống hệt nhau. Sai số lượng tử hóa không quá 2⁻⁴⁰ · A\_cov cho mỗi tam giác, không ảnh hưởng tới kết quả ở cỡ bài toán này.

### **Lazy greedy**

Cách cài trực tiếp tính lại gain của mọi viewpoint ở mỗi vòng. Lazy greedy (Minoux, 1978) dùng Bổ đề 1: gain chỉ giảm, nên một giá trị gain cũ là cận trên của gain hiện tại.

Thuật toán 2\. Lazy greedy với max-heap. Khóa của heap là cặp (−gain, chỉ số), so sánh theo thứ tự từ điển, nên phần tử nhỏ nhất là viewpoint có gain lớn nhất, hòa thì chỉ số nhỏ nhất.

`LAZY-GREEDY(Vis, a, τ):`
  `T ← τ · A_cov;  S ← ∅;  covered ← 0;  rem như Thuật toán 1`
  `H ← heapify({(−gain_0(v), v) : gain_0(v) > 0})`
  `while covered < T:`
    `(·, v) ← pop(H)`
    `g ← Σ_{f ∈ Vis(v)} rem[f]          // tính lại gain hiện tại`
    `if g = 0: continue                  // không bao giờ còn hữu ích, bỏ hẳn`
    `if H rỗng or (−g, v) ≤ top(H):`
      `S ← S ∪ {v};  covered ← covered + g;  rem[f] ← 0 với f ∈ Vis(v)`
    `else: push(H, (−g, v))               // gain đã giảm, đưa lại vào heap`
  `return S`

Bất biến: với mọi phần tử (−g̃, u) trong heap, g̃ ≥ gain hiện tại của u. Đúng lúc khởi tạo; giữ nguyên khi S lớn lên (Bổ đề 1); phần tử đưa lại vào heap mang gain vừa tính nên đúng bằng gain hiện tại.

Mệnh đề 1\. Lazy greedy chọn đúng dãy viewpoint của Thuật toán 1\. Chứng minh: khi chọn v, khóa (−g, v) của nó tính bằng gain thật và không lớn hơn khóa nhỏ nhất top(H) còn trong heap. Theo bất biến, khóa trong heap của mỗi u nhỏ hơn hoặc bằng khóa thật (−gain(u), u). Vậy (−g, v) nhỏ hơn hoặc bằng khóa thật của mọi viewpoint khác, tức v là argmax theo đúng quy tắc phá hòa của Thuật toán 1\. Viewpoint bị bỏ vì g \= 0 không bao giờ là argmax khi covered \< T. Unit test test\_variants\_identical\_and\_feasible kiểm tra ba cách cài trả về cùng dãy trên 120 instance ngẫu nhiên (20 seed, τ ∈ {0,7; 0,9; 1}, diện tích đều và không đều).

Điều kiện dừng: giữa hai lần chọn, gain của mỗi viewpoint không đổi; một viewpoint chỉ bị đưa lại vào heap khi gain của nó đã giảm so với khóa cũ, nên mỗi viewpoint bị đưa lại nhiều nhất một lần giữa hai lần chọn. Số lần pop vì vậy hữu hạn, cụ thể N\_pop ≤ m \+ k · m.

### **Cách cài thứ ba: cập nhật tăng dần**

Giữ mảng gain\[v\]. Khi một tam giác f lần đầu được phủ, trừ a\_f khỏi gain\[u\] của mọi u nhìn thấy f, đọc theo cột của Vis (định dạng CSC); mỗi vòng chỉ còn tìm argmax trên mảng. Mỗi tam giác được phủ đúng một lần nên tổng số lần cập nhật đúng bằng nnz. Đây là lựa chọn thiết kế được so sánh với lazy greedy trong mục thực nghiệm.

### **Hậu xử lý: loại viewpoint thừa**

Greedy có thể chọn một viewpoint mà về sau các viewpoint chọn sau phủ lại toàn bộ phần đóng góp của nó. Bước prune duyệt S theo thứ tự ngược với thứ tự chọn và bỏ v nếu S \\ {v} vẫn đạt ngưỡng; cài bằng mảng đếm cnt\[f\] \= số viewpoint đã chọn phủ f, nên phần diện tích mất khi bỏ v là tổng a\_f trên các f ∈ Vis(v) có cnt\[f\] \= 1. Bước này giữ tính khả thi và không bao giờ làm |S| tăng, nên mọi cận xấp xỉ của greedy vẫn đúng cho greedy \+ prune.

## **Chứng minh tỷ lệ xấp xỉ H(n)**

Phạm vi: τ \= 100%, greedy chọn theo số tam giác mới được phủ, tức Thuật toán 1 với a\_f \= 1 (tùy chọn weights="count" trong mã). Đặt n \= |F\_cov|, OPT là số viewpoint ít nhất phủ F\_cov, và H(n) \= 1 \+ 1/2 \+ ... \+ 1/n.

Định lý 1\. Greedy trả về k ≤ H(n) · OPT ≤ (ln n \+ 1\) · OPT viewpoint.

Chứng minh. Giả sử greedy chọn v\_1, ..., v\_k, và vòng t phủ thêm tập N\_t gồm \|N\_t\| ≥ 1 tam giác mới. Gán cho mỗi tam giác trong N\_t giá p(f) \= 1 / \|N\_t\|. Mỗi vòng đóng góp đúng 1 vào tổng giá, nên Σ\_f p(f) \= k.

Đánh số các tam giác theo thứ tự được phủ: f\_1, f\_2, ..., f\_n (trong cùng một vòng xếp tùy ý). Xét f\_j, được phủ ở vòng t. Ngay trước vòng t còn ít nhất n − j \+ 1 tam giác chưa phủ, vì f\_j, ..., f\_n đều chưa phủ. Lời giải tối ưu dùng OPT viewpoint phủ toàn bộ chúng, nên theo nguyên lý chuồng bồ câu có một viewpoint trong lời giải tối ưu phủ ít nhất (n − j \+ 1\) / OPT tam giác chưa phủ. Greedy chọn viewpoint phủ nhiều tam giác chưa phủ nhất, nên \|N\_t\| ≥ (n − j \+ 1\) / OPT, suy ra p(f\_j) ≤ OPT / (n − j \+ 1).

Cộng lại: k \= Σ\_j p(f\_j) ≤ OPT · (1/n \+ 1/(n − 1\) \+ ... \+ 1/1) \= H(n) · OPT.

Cuối cùng, vì 1/i ≤ ∫\_{i−1}^{i} dx / x với i ≥ 2, ta có H(n) ≤ 1 \+ ∫\_1^n dx / x \= 1 \+ ln n. ∎

Cận chặt hơn H(Δ), với Δ \= max\_v \|Vis(v)\|. Xét một tập O\* trong lời giải tối ưu và một vòng t làm số tam giác chưa phủ của O\* giảm từ u xuống u' \< u. Đầu vòng t, viewpoint ứng với O\* còn phủ được u tam giác mới, nên \|N\_t\| ≥ u và mỗi tam giác của O\* được phủ ở vòng này có giá không quá 1/u. Tổng giá của chúng không quá (u − u') / u ≤ 1/u \+ 1/(u − 1\) \+ ... \+ 1/(u' \+ 1\) \= H(u) − H(u'). Cộng theo các vòng, từ u \= \|O\*\| xuống 0, tổng giá các tam giác của O\* không quá H(\|O\*\|) ≤ H(Δ). Mỗi tam giác thuộc ít nhất một tập tối ưu nên k \= Σ\_f p(f) ≤ Σ\_{O\*} Σ\_{f ∈ O\*} p(f) ≤ OPT · H(Δ). Trên mesh của nhóm Δ khoảng 30, nên H(Δ) ≈ 4,0 trong khi ln n \+ 1 ≈ 6,9 với n \= 352\. Chvátal (1979) chứng minh cận này còn đúng khi so với giá trị LP: k ≤ H(Δ) · z\_LP; mục thực nghiệm kiểm tra cả hai.

Cận không cải thiện được về bậc cho greedy. Họ instance trong unit test test\_greedy\_worst\_case\_family: hai hàng tam giác chia thành các khối cỡ 2, 4, ..., 2ᵗ; hai viewpoint "hàng" phủ toàn bộ (OPT \= 2), còn mỗi khối có một viewpoint riêng phủ cả hai hàng của khối. Ở mỗi vòng, khối lớn nhất còn lại có nhiều tam giác chưa phủ hơn một hàng, nên greedy chọn t viewpoint khối. Tỷ số t/2 tăng theo log₂ n.

Mở rộng ngoài phạm vi chứng minh (trích dẫn, chưa tự chứng minh lại):

* τ \< 100% và đếm theo tam giác: greedy đạt H(min(Δ, ⌈τ n⌉)) (Slavík, 1997).
* Có trọng số diện tích: c là hàm submodular đơn điệu nhận giá trị nguyên sau lượng tử hóa, nên áp dụng được cận của Wolsey (1982) cho submodular set cover; cận phụ thuộc tỷ số giữa max\_v c({v}) và diện tích tam giác nhỏ nhất, xấp xỉ 1 \+ ln(Δ · a\_max / a\_min).

Pipeline mặc định chọn theo diện tích vì τ \< 100% được tính theo diện tích. Ở τ \= 100%, thực nghiệm không thấy khác biệt có ý nghĩa giữa chọn theo diện tích và theo số tam giác (mục thực nghiệm).

## **ILP và LP relaxation**

Biến x\_v ∈ {0, 1} cho viewpoint được chọn và y\_f ∈ {0, 1} cho tam giác được tính là đã phủ, f ∈ F\_cov.

min Σ\_v x\_v
s.t. y\_f ≤ Σ\_{v : f ∈ Vis(v)} x\_v với mọi f ∈ F\_cov    (chỉ được tính f là đã phủ khi có viewpoint chọn nhìn thấy f)
  Σ\_f a\_f y\_f ≥ τ · A\_cov
  x\_v, y\_f ∈ {0, 1}

Khi τ \= 100%, mọi y\_f buộc bằng 1 và mô hình gọn lại thành set cover cổ điển min Σ x\_v với Σ\_{v : f ∈ Vis(v)} x\_v ≥ 1 cho mọi f; mã dựng trực tiếp dạng gọn này (m biến, \|F\_cov\| ràng buộc). Khi τ \< 100% có m \+ \|F\_cov\| biến và \|F\_cov\| \+ 1 ràng buộc.

LP relaxation thay ràng buộc nguyên bằng 0 ≤ x\_v, y\_f ≤ 1\. Mọi nghiệm nguyên là nghiệm LP nên z\_LP ≤ OPT. Do đó với cùng nghiệm greedy k:

(k − OPT) / OPT ≤ (k − z\_LP) / z\_LP,

tức gap so với cận LP là cận trên của gap thật. Gap so với LP dùng được trên instance lớn, nơi ILP không giải tới tối ưu được.

Cả ILP và LP giải bằng HiGHS qua scipy.optimize.milp, với mip\_rel\_gap \= 0 để kết quả "optimal" nghĩa là đã chứng minh tối ưu. Khi hết thời gian, HiGHS trả về nghiệm tốt nhất tìm được và cận dưới (dual bound); báo cáo ghi cả hai. Đây là solver của thư viện, dùng làm lời giải tham chiếu; phần greedy, lazy greedy và prune do nhóm tự cài.

Ở τ \< 100%, LP relaxation yếu hơn: có thể "phủ một phần" mỗi tam giác bằng x\_v phân số, và nghiệm LP hiếm khi nguyên (thực nghiệm: 0/30 và 0/30 seed ở τ \= 95% so với 15/30 và 18/30 ở τ \= 100%).

## **Độ phức tạp**

Ký hiệu: m \= \|V\|, n \= \|F\|, nnz \= Σ\_v \|Vis(v)\| là số phần tử khác 0 của Vis, k \= \|S\|, Δ \= max\_v \|Vis(v)\|, N\_pop là số lần pop heap.

Cấu trúc dữ liệu:

* Vis lưu dạng thưa theo hàng (CSR) để đọc Vis(v), và một bản theo cột (CSC) để đọc các viewpoint nhìn thấy f. Dựng cả hai: thời gian và bộ nhớ O(m \+ n \+ nnz).
* rem\[f\] (hoặc cờ đã phủ) là mảng độ dài n.
* Lazy greedy dùng binary heap của các cặp (−gain, chỉ số), tối đa m phần tử.

| Cách cài | Thời gian xấu nhất | Bộ nhớ thêm | Ghi chú |
| :---- | :---- | :---- | :---- |
| Greedy trực tiếp | O(k · nnz) | O(m \+ n) | Mỗi vòng nhân ma trận thưa với rem: O(nnz), argmax O(m). Vì k có thể tới min(m, n), xấu nhất là O(min(m, n) · nnz). |
| Cập nhật tăng dần | O(nnz \+ k · m) | O(m \+ n) | Mỗi tam giác được phủ một lần, cột của nó duyệt một lần: tổng O(nnz) cập nhật; argmax O(m) mỗi vòng. |
| Lazy greedy | O(nnz \+ m \+ N\_pop · (log m \+ Δ)) | O(m) cho heap | Khởi tạo O(nnz) và heapify O(m). Mỗi pop O(log m) và một lần tính lại gain O(\|Vis(v)\|) ≤ O(Δ). Xấu nhất N\_pop ≤ m \+ k · m nên cận xấu nhất không tốt hơn greedy trực tiếp; lợi thế nằm ở thực tế N\_pop nhỏ (đo được N\_pop ≈ 3m). |
| Prune | O(Σ\_{v ∈ S} \|Vis(v)\|) | O(n) | Một lượt dựng cnt, một lượt thử bỏ từng v. |
| ILP | Mũ (nhánh cận) | Phụ thuộc solver | m biến khi τ \= 100%; m \+ \|F\_cov\| biến khi τ \< 100%. |
| LP | Đa thức với phương pháp điểm trong | O(nnz) cho ma trận ràng buộc | HiGHS mặc định dùng đơn hình đối ngẫu, không có cận đa thức nhưng nhanh trong thực tế. |

Theo cận xấu nhất, cách cài tăng dần tốt nhất. Lazy greedy được giữ làm mặc định vì không cần bản CSC và trong đo đạc nhanh ngang cách tăng dần.

## **Thực nghiệm**

### **Thiết lập**

Máy: Intel Xeon 2,10 GHz, 2 nhân, Linux x86\_64, Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1 (HiGHS đi kèm), pandas 3.0.5. Mã ở commit bcba205 (gap, ablation, giới hạn ILP) và 5fca104 (scaling); thư mục setcover/ giống nhau ở hai commit. Lệnh: python \-m setcover.study gap | ablation | scaling | ilp\_limits \--config configs/setcover\_study.json, rồi python \-m setcover.study\_report để sinh bảng và hình. Môi trường lưu ở results/tv2/env.json; tham số (seed, |V|, θ, τ) nằm trong configs/setcover\_study.json.

\[Cần làm khi push: commit trên đây là commit cục bộ; sau khi đưa vào repo nhóm, chạy lại các lệnh trên và thay bằng commit trên repo.\]

Mesh (sơ bộ, thay bằng mesh thật khi geometry/ xong):

* L: khối chữ L, mặt bằng 20 × 20 m, hai cánh rộng 10 m, cao 10 m; 352 tam giác, 1.100 m².
* U: khối chữ U có sân trong hở một phía, 25 × 20 m, cao 10 m; 488 tam giác, 1.525 m².
* Tường chia thành cột rộng 2,5 m và bốn hàng cao 1,5; 2; 2,5; 4 m, mái chia ô 2,5 × 2,5 m, nên diện tích tam giác từ 1,875 đến 5 m². Không có mặt đáy.

Ứng viên: lấy mẫu normal-offset, điểm ngẫu nhiên trên một tam giác (xác suất theo diện tích) dời theo pháp tuyến 3 đến 6 m, camera nhìn ngược pháp tuyến; loại điểm thấp hơn 1 m hoặc nằm trong khối. Camera: FOV 90° (nón), khoảng cách 1 đến 8 m. Mặc định \|V\| \= 200, θ \= 60°, τ \= 100%. Mỗi cấu hình chạy seed 0 đến 29; báo trung vị \[Q1; Q3\].

Kiểm định: Wilcoxon signed-rank bắt cặp theo seed, hiệu chỉnh Holm trên 8 phép so sánh ở bảng 2 (4 nhóm × 2 cặp).

### **Optimality gap pha 1**

Gap \= (k\_greedy − OPT) / OPT với OPT là lời giải ILP đã chứng minh tối ưu. Cả 960 lần giải ILP trên mesh L và U (bảng 1, 4, 5, 6\) đều đạt "optimal"; bảng 3 là họ instance khác, nơi ILP có lúc hết giờ.

Bảng 1\. Greedy, greedy \+ prune, ILP và LP trên mesh không quá 500 tam giác, \|V\| \= 200, θ \= 60°, 30 seed.

| Mesh | τ | Greedy | Greedy \+ prune | ILP (OPT) | LP | Gap greedy (%) | Gap greedy \+ prune (%) | Gap so với LP (%) | Tỷ số lớn nhất k / OPT | Thời gian ILP (s) |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| L | 100% | 31 \[29; 32\] | 30 \[28; 30,8\] | 27,5 \[26; 29\] | 27,2 \[26; 28,7\] | 10,3 \[7,5; 14,2\] | 7,0 \[3,7; 10,2\] | 11,3 \[9,3; 14,2\] | 1,222 | 0,011 |
| L | 95% | 20,5 \[20; 21,8\] | 20 \[20; 21,8\] | 19 \[19; 20\] | 18,8 \[18,2; 19,8\] | 5,3 \[5,0; 8,5\] | 5,3 \[5,0; 5,6\] | 8,8 \[7,8; 11,1\] | 1,176 | 0,11 |
| U | 100% | 43 \[42; 45\] | 41,5 \[40; 44\] | 40 \[38; 41\] | 40 \[38; 40,5\] | 7,5 \[5,3; 12,7\] | 5,1 \[3,2; 7,5\] | 9,2 \[6,2; 13,1\] | 1,194 | 0,010 |
| U | 95% | 29 \[28; 30\] | 29 \[28; 30\] | 28 \[27; 29\] | 27,5 \[26,4; 28\] | 3,8 \[3,6; 7,1\] | 3,7 \[3,6; 7,1\] | 7,6 \[5,9; 9,4\] | 1,120 | 0,15 |

Bảng 2\. Kiểm định trên cùng dữ liệu (30 seed mỗi dòng).

| Mesh | τ | Số seed greedy \= OPT | p (greedy so với ILP), sau Holm | Số seed prune giảm \|S\| | p (prune), sau Holm | Số seed LP nguyên |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| L | 100% | 0 | 1,0 × 10⁻⁵ | 19 | 2,9 × 10⁻⁴ | 15 |
| L | 95% | 2 | 1,0 × 10⁻⁵ | 5 | 0,051 | 0 |
| U | 100% | 0 | 1,0 × 10⁻⁵ | 21 | 2,0 × 10⁻⁴ | 18 |
| U | 95% | 1 | 1,0 × 10⁻⁵ | 2 | 0,157 | 0 |

Hình: results/figures/tv2\_gap\_box.png (boxplot gap theo nhóm).

Nhận xét:

* Greedy kém ILP có ý nghĩa thống kê ở cả bốn nhóm, nhưng mức kém nhỏ: trung vị 4 đến 10%, tỷ số lớn nhất 1,22. Các tỷ số này là của greedy chọn theo diện tích, nên không so được với H(Δ), vì Định lý 1 chỉ đúng khi chọn theo số tam giác và τ \= 100%. Khi chạy đúng điều kiện đó trên cùng dữ liệu, k / OPT và k / z\_LP lớn nhất đều là 1,23, thấp hơn nhiều so với H(Δ) ≈ 4,0 (Δ ≈ 30).
* Prune giảm \|S\| ở khoảng 2/3 số seed khi τ \= 100% (gap 10,3% xuống 7,0% trên L) và có ý nghĩa sau Holm; ở τ \= 95% tác dụng nhỏ và không có ý nghĩa ở mức 0,05. Giải thích: khi τ \= 100%, những vòng cuối greedy phải chọn viewpoint chỉ để phủ vài tam giác lẻ, và các viewpoint này thường phủ lại phần của viewpoint chọn sớm; khi τ \< 100%, greedy dừng trước khi tới phần đuôi đó.
* Ở τ \= 100%, LP nguyên ở 15/30 và 18/30 seed, và ILP giải xong trong khoảng 0,01 s. Instance visibility trên mesh nhỏ này dễ cho ILP, nên ở cỡ không quá 500 tam giác có thể dùng ILP thay greedy cho pha 1\.
* Chọn theo số tam giác thay vì diện tích ở τ \= 100%: trung vị 30,5 so với 31 (L) và 43 so với 43 (U); Wilcoxon chưa hiệu chỉnh p \= 0,58 và 0,11, không có khác biệt có ý nghĩa. Diện tích tam giác trên mesh này chỉ chênh tối đa 2,7 lần nên kết luận cần kiểm tra lại trên mesh thật.

### **Giới hạn của ILP**

Để biết ILP còn dùng được tới đâu, nhóm chạy họ instance mặt tiền phẳng: n ô vuông đơn vị, m \= n/4 viewpoint, mỗi viewpoint nhìn các ô trong bán kính 4 (khoảng 50 ô), τ \= 100%, giới hạn 30 s, 3 seed.

Bảng 3\. Greedy so với ILP khi instance lớn dần (trung vị 3 seed).

| n | m | Greedy | ILP (nghiệm tốt nhất) | Cận dưới ILP | LP | Gap greedy so với nghiệm ILP (%) | Gap greedy so với cận dưới (%) | Thời gian ILP (s) | Thời gian greedy (s) |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| 500 | 125 | 23 | 17 (tối ưu) | 17 | 16,3 | 41 | 41 | 0,20 | 0,0007 |
| 1.000 | 250 | 41 | 30 (tối ưu) | 30 | 29,4 | 34 | 34 | 1,3 | 0,0013 |
| 2.000 | 500 | 79 | 60 | 56 | 55,8 | 32 | 41 | 30 (hết giờ) | 0,0026 |
| 8.000 | 2.000 | 297 | 241 | 206 | 205,1 | 24 | 46 | 30 (hết giờ) | 0,011 |
| 32.000 | 8.000 | 1.168 | 2.533 | 19 | không xong trong 60 s | — | — | 30 (hết giờ) | 0,067 |

Nhận xét: trên họ instance này greedy kém xa hơn (gap 34 đến 41% so với tối ưu, so với 4 đến 10% trên mesh L và U), vì các đĩa chồng lấn đều nhau tạo nhiều lựa chọn gần ngang nhau ở mỗi vòng. ILP chứng minh được tối ưu tới n \= 1.000; từ n \= 2.000 chỉ cho nghiệm tốt hơn greedy kèm cận dưới; tới n \= 32.000, sau 30 s nghiệm ILP còn tệ hơn greedy hai lần và LP không giải xong trong 60 s. Kết luận: số tam giác không đủ để đoán ILP có giải xong hay không. Họ này hết giờ từ n \= 2.000, còn mbs\_3k của pipeline có 2.499 tam giác mà ILP vẫn chứng minh tối ưu ở cả 30 seed. Nên thử ILP trước trong ngân sách thời gian; khi hết giờ thì dùng greedy \+ prune và chỉ báo được gap so với cận LP hoặc cận dưới của ILP.

### **Ablation τ, θ, \|V\|**

Bảng 4\. Ảnh hưởng của τ (\|V\| \= 200, θ \= 60°, 30 seed).

| Mesh | τ | Greedy | ILP (OPT) | Gap greedy (%) | Số pop heap | Thời gian ILP (s) |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| L | 80% | 13 \[12; 13\] | 12 \[12; 13\] | 0 \[0; 0\] | 160 | 0,090 |
| L | 90% | 17 \[16; 18\] | 16 \[15; 17\] | 5,9 \[0; 6,3\] | 228 | 0,10 |
| L | 95% | 20,5 \[20; 21,8\] | 19 \[19; 20\] | 5,3 \[5,0; 8,5\] | 268 | 0,11 |
| L | 98% | 25 \[24; 26\] | 23 \[22; 24\] | 8,7 \[4,8; 12,5\] | 306 | 0,14 |
| L | 100% | 31 \[29; 32\] | 27,5 \[26; 29\] | 10,3 \[7,5; 14,2\] | 356 | 0,011 |
| U | 80% | 18 \[18; 19\] | 18 \[17; 18\] | 0 \[0; 5,6\] | 155 | 0,12 |
| U | 90% | 24 \[23; 25\] | 23 \[22; 24\] | 4,3 \[0; 4,6\] | 230 | 0,13 |
| U | 95% | 29 \[28; 30\] | 28 \[27; 29\] | 3,8 \[3,6; 7,1\] | 273 | 0,16 |
| U | 98% | 35 \[34; 36\] | 33 \[32; 34\] | 6,5 \[3,8; 9,1\] | 307 | 0,14 |
| U | 100% | 43 \[42; 45\] | 40 \[38; 41\] | 7,5 \[5,3; 12,7\] | 356 | 0,010 |

Bảng 5\. Ảnh hưởng của góc tới tối đa θ (\|V\| \= 200, τ \= 100%, 30 seed).

| Mesh | θ | Diện tích phủ được A\_cov / A (%) | nnz(Vis) | Greedy | ILP (OPT) | Gap greedy (%) |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| L | 30° | 94,9 | 1.146 | 68,5 \[66; 70,8\] | 64,5 \[63; 66,8\] | 5,4 \[3,3; 7,6\] |
| L | 45° | 100 | 2.871 | 31 \[29; 33\] | 28 \[26,2; 29\] | 10,4 \[7,2; 14,2\] |
| L | 60° | 100 | 2.884 | 31 \[29; 32\] | 27,5 \[26; 29\] | 10,3 \[7,5; 14,2\] |
| L | 75° | 100 | 2.897 | 30 \[28; 32\] | 27,5 \[26; 29\] | 10,5 \[7,5; 13,3\] |
| U | 30° | 89,5 | 1.134 | 89 \[86; 91\] | 86 \[82,2; 88,5\] | 3,4 \[2,3; 4,6\] |
| U | 45° | 99,7 | 2.816 | 44 \[42; 45,8\] | 40 \[38,2; 41,8\] | 8,5 \[5,3; 12,2\] |
| U | 60° | 99,7 | 2.838 | 43 \[42; 45\] | 40 \[38; 41\] | 7,5 \[5,3; 12,7\] |
| U | 75° | 99,8 | 2.864 | 43 \[41,2; 44,8\] | 39 \[38; 40\] | 8,0 \[7,1; 12,7\] |

Bảng 6\. Ảnh hưởng của số ứng viên \|V\| (θ \= 60°, τ \= 100%, 30 seed).

| Mesh | \|V\| | A\_cov / A (%) | nnz(Vis) | Greedy | ILP (OPT) | Gap greedy (%) | Số pop heap | Thời gian ILP (s) |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| L | 50 | 87,6 | 718 | 29 \[28; 30\] | 28 \[26; 29\] | 3,6 \[0; 7,0\] | 90 | 0,002 |
| L | 100 | 97,7 | 1.459 | 34 \[32; 35\] | 31 \[29,2; 32\] | 9,7 \[6,1; 12,3\] | 187 | 0,008 |
| L | 200 | 100 | 2.884 | 31 \[29; 32\] | 27,5 \[26; 29\] | 10,3 \[7,5; 14,2\] | 356 | 0,011 |
| L | 400 | 100 | 5.800 | 27 \[26; 29\] | 23 \[23; 24\] | 15,2 \[9,4; 22,5\] | 679 | 0,020 |
| L | 800 | 100 | 11.559 | 25 \[24; 26\] | 21 \[21; 22\] | 16,2 \[13,0; 20,0\] | 1.290 | 0,038 |
| U | 50 | 75,5 | 720 | 35 \[33; 36\] | 34 \[32; 35\] | 0 \[0; 3,1\] | 85 | 0,002 |
| U | 100 | 94,3 | 1.426 | 43 \[41,2; 46\] | 42 \[40; 44\] | 2,7 \[2,3; 7,3\] | 180 | 0,004 |
| U | 200 | 99,7 | 2.838 | 43 \[42; 45\] | 40 \[38; 41\] | 7,5 \[5,3; 12,7\] | 356 | 0,010 |
| U | 400 | 100 | 5.754 | 39 \[38; 40\] | 34 \[33; 35\] | 14,5 \[11,8; 17,6\] | 689 | 0,020 |
| U | 800 | 100 | 11.463 | 35 \[33,2; 36\] | 30 \[29,2; 31\] | 13,3 \[12,5; 19,8\] | 1.280 | 0,038 |

Hình: results/figures/tv2\_ablation.png (ba ô: τ, θ, \|V\|; nét liền là greedy, nét đứt là ILP, dải màu là IQR).

Nhận xét:

* τ: phần đuôi rất đắt. Trên L, đi từ 95% lên 100% diện tích làm số viewpoint tối ưu tăng từ 19 lên 27,5 (thêm 45%) để phủ 5% diện tích cuối. Gap của greedy cũng tăng theo τ (0% ở τ \= 80%, 10% ở τ \= 100%), cùng lý do với tác dụng của prune ở trên. Khi chọn τ cho cả pipeline, nên cân nhắc 95 đến 98% thay vì 100%: số viewpoint tối ưu giảm khoảng 30% ở τ \= 95% và khoảng 17% ở τ \= 98% so với τ \= 100%, nên bài toán TSP pha 2 nhỏ hơn tương ứng.
* θ: từ 45° đến 75° kết quả gần như không đổi, còn 30° làm nnz giảm 60% và số viewpoint tăng hơn gấp đôi, đồng thời làm 5 đến 10% diện tích không còn phủ được. Lý do: với cách lấy mẫu normal-offset và nửa góc FOV 45°, phần lớn tam giác được nhìn với góc tới dưới 45° sẵn, nên θ chỉ thực sự ràng buộc khi nhỏ hơn khoảng 45°. Kết luận này phụ thuộc chiến lược lấy mẫu của TV1 và cần chạy lại với mesh thật.
* \|V\|: OPT giảm đều khi thêm ứng viên (27,5 xuống 21 trên L khi \|V\| từ 200 lên 800), vì có nhiều lựa chọn tốt hơn. Gap của greedy lại tăng (10% lên 16%): nhiều ứng viên chồng lấn thì greedy càng dễ chọn sai sớm. Ở \|V\| \= 50 và 100, số viewpoint nhỏ hơn không có nghĩa là tốt hơn: A\_cov chỉ còn 75 đến 98% nên ngưỡng nhẹ hơn; các cột này không so trực tiếp được với \|V\| ≥ 200\. Mặc định \|V\| \= 200 là mức nhỏ nhất để A\_cov đạt gần 100% trên cả hai mesh.

### **Scaling và lựa chọn cách cài greedy**

Họ instance mặt tiền phẳng như bảng 3, n từ 1.000 đến 128.000, m \= n/4, τ \= 100%, một tiến trình, trung vị 3 seed. Greedy trực tiếp chỉ chạy tới n \= 16.000.

Bảng 7\. Thời gian và bộ đếm độc lập ngôn ngữ của ba cách cài (k giống nhau ở cả ba).

| n | m | nnz | k | Trực tiếp: thời gian (s) | Trực tiếp: phần tử Vis đã đọc | Tăng dần: thời gian (s) | Tăng dần: số cập nhật | Lazy: thời gian (s) | Lazy: số pop | Lazy: phần tử Vis đã đọc |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| 1.000 | 250 | 11.278 | 41 | 0,0033 | 460.799 | 0,0015 | 22.556 | 0,0012 | 703 | 43.565 |
| 2.000 | 500 | 23.122 | 79 | 0,0055 | 1.826.638 | 0,0028 | 46.244 | 0,0024 | 1.441 | 90.685 |
| 4.000 | 1.000 | 47.256 | 152 | 0,017 | 7.144.760 | 0,0056 | 94.512 | 0,0052 | 2.912 | 186.871 |
| 8.000 | 2.000 | 96.495 | 297 | 0,073 | 28.697.328 | 0,012 | 192.990 | 0,011 | 5.934 | 385.483 |
| 16.000 | 4.000 | 195.308 | 592 | 0,32 | 115.622.336 | 0,022 | 390.616 | 0,023 | 12.132 | 790.826 |
| 32.000 | 8.000 | 394.696 | 1.168 | — | — | 0,044 | 789.392 | 0,047 | 24.438 | 1.605.048 |
| 64.000 | 16.000 | 793.321 | 2.336 | — | — | 0,095 | 1.586.642 | 0,12 | 50.013 | 3.278.793 |
| 128.000 | 32.000 | 1.592.345 | 4.644 | — | — | 0,20 | 3.184.690 | 0,26 | 99.911 | 6.572.594 |

Hình: results/figures/tv2\_scaling\_loglog.png (trái: thời gian; phải: bộ đếm, kèm đường tham chiếu hệ số góc 1 và 2).

Hệ số góc trên đồ thị log-log, so với lý thuyết (ở họ này nnz ∝ n và k ∝ n, hệ số góc của k đo được 0,98):

* Trực tiếp: 1,99 theo số phần tử đọc, khớp O(k · nnz) \= O(n²). Theo thời gian 1,69, thấp hơn 2 vì ở n nhỏ chi phí cố định của Python và NumPy chiếm phần lớn.
* Tăng dần: 1,02 theo số cập nhật và 1,01 theo thời gian. Số cập nhật đúng bằng 2 · nnz ở mọi cỡ (nnz lần khởi tạo, nnz lần trừ), khớp với phân tích.
* Lazy: 1,03 theo số phần tử đọc, 1,11 theo thời gian, khớp O(nnz \+ N\_pop (log m \+ Δ)) với N\_pop tỷ lệ m. Số pop N\_pop bằng 2,8 đến 3,1 lần m, tức mỗi viewpoint chỉ bị tính lại khoảng 3 lần trong suốt thuật toán, rất xa cận xấu nhất m \+ k · m. Tính trên mỗi viewpoint được chọn, N\_pop / k tăng chậm từ 17 lên 21,5.
* Trên mesh L và U (bảng 6), N\_pop / m nằm trong khoảng 1,6 đến 1,9 với mọi \|V\| từ 50 đến 800.

So sánh cách cài: ở n \= 16.000, lazy và tăng dần nhanh hơn trực tiếp khoảng 14 lần, và khoảng cách tăng tuyến tính theo n. Giữa lazy và tăng dần chênh dưới 30%, tăng dần nhanh hơn một chút ở n lớn nhất. Vì lazy greedy chọn đúng dãy viewpoint như hai cách kia (Mệnh đề 1), lựa chọn này chỉ ảnh hưởng thời gian, không ảnh hưởng chất lượng.

Profiling (cProfile, lazy greedy, n \= 128.000): vòng lặp Python của greedy\_lazy 41%, thao tác heap (heappop, heappush) 28%, tính lại gain (tổng trên một hàng) 17%, nhân ma trận khởi tạo và heapify dưới 1%, còn lại 13%. Phần tốn nhất là chi phí thông dịch trên mỗi lần pop, nên muốn nhanh hơn thì phải giảm số pop hoặc chuyển vòng lặp sang mã biên dịch, không phải tối ưu bước khởi tạo. Ở cỡ mesh của bài (dưới vài chục nghìn tam giác), pha 1 chạy dưới 0,1 s và không phải nút cổ chai của pipeline so với ray casting (TV1) và A\* (TV4).

## **Tóm tắt các đảm bảo**

* Greedy, lazy greedy và cách tăng dần trả về cùng một tập S, luôn khả thi, dừng sau k ≤ min(m, \|F\_cov\|) vòng.
* τ \= 100%, chọn theo số tam giác: k ≤ H(Δ) · OPT ≤ H(n) · OPT ≤ (ln n \+ 1\) · OPT, và k ≤ H(Δ) · z\_LP. Với set cover tổng quát, không thuật toán đa thức nào có bậc tốt hơn trừ khi P \= NP.
* τ \< 100% hoặc chọn theo diện tích: cận theo Slavík (1997) và Wolsey (1982), trích dẫn.
* Prune giữ tính khả thi và không làm \|S\| tăng.
* ILP với HiGHS cho lời giải tối ưu đã chứng minh khi trạng thái là "optimal"; LP cho cận dưới, gap so với LP là cận trên của gap thật.

## **Hạn chế và việc còn lại**

* Chưa nối với geometry/: số liệu mesh L, U là sơ bộ. Khi có Vis thật, chạy lại bảng 1, 2, 4, 5, 6 bằng runner chung của TV4 (cùng seed, cùng mesh với các pha khác).
* Mesh tổng hợp có diện tích tam giác ít chênh lệch (1,875 đến 5 m²), nên so sánh chọn theo diện tích và theo số tam giác chưa có sức nặng; cần lặp lại trên mesh thật.
* Thời gian đo trên máy 2 nhân; bảng 1, 4, 5, 6 chạy 2 tiến trình song song nên chỉ so tương đối; bảng 7 chạy một tiến trình.
* Pha 1 tối thiểu số viewpoint, không quan tâm vị trí của chúng; ảnh hưởng của cách tách này lên độ dài tour do TV5 phân tích.
* Chưa có kiểm tra tính đúng của cận Slavík và Wolsey bằng thực nghiệm riêng.

## **Gợi ý cho phần video (4 đến 4,5 phút)**

* 0:00–0:40 Bài toán pha 1 trên ma trận Vis; vì sao NP-khó (vẽ phép dựng từ Vertex Cover trên một đồ thị 4 đỉnh).
* 0:40–1:50 Greedy và lazy greedy: chạy tay một ví dụ nhỏ, chỉ ra lúc phần tử bị đưa lại vào heap và vì sao vẫn chọn đúng argmax (submodular).
* 1:50–2:50 Chứng minh H(n) bằng cách gán giá; ví dụ hai hàng cho thấy greedy có thể kém log n lần.
* 2:50–3:30 Mô hình ILP và LP, vì sao gap so với LP là cận trên.
* 3:30–4:30 Kết quả: bảng 1 (gap 4 đến 10%, prune), hình ablation τ (phần đuôi 5% cuối), đồ thị log-log ba cách cài.

## **Tài liệu tham khảo của phần này**

* Karp, R. M. (1972). Reducibility among combinatorial problems. Complexity of Computer Computations, Plenum.
* Johnson, D. S. (1974). Approximation algorithms for combinatorial problems. Journal of Computer and System Sciences, 9(3).
* Lovász, L. (1975). On the ratio of optimal integral and fractional covers. Discrete Mathematics, 13(4).
* Chvátal, V. (1979). A greedy heuristic for the set-covering problem. Mathematics of Operations Research, 4(3).
* Minoux, M. (1978). Accelerated greedy algorithms for maximizing submodular set functions. Optimization Techniques, LNCS 7, Springer.
* Wolsey, L. A. (1982). An analysis of the greedy algorithm for the submodular set covering problem. Combinatorica, 2(4).
* Lee, D. T., Lin, A. K. (1986). Computational complexity of art gallery problems. IEEE Transactions on Information Theory, 32(2).
* Slavík, P. (1997). Improved performance of the greedy algorithm for partial cover. Information Processing Letters, 64(5).
* Feige, U. (1998). A threshold of ln n for approximating set cover. Journal of the ACM, 45(4).
* Dinur, I., Steurer, D. (2014). Analytical approach to parallel repetition. STOC 2014\.
* Huangfu, Q., Hall, J. A. J. (2018). Parallelizing the dual revised simplex method. Mathematical Programming Computation, 10(1). (HiGHS)
* Bircher, A. et al. (2016). Three-dimensional coverage path planning via viewpoint resampling and tour optimization for aerial robots. Autonomous Robots, 40(6).

## Kiểm chứng TV2 trên mesh thật và 10 câu hỏi bảo vệ

Các bảng L và U ở trên dùng hình học mô phỏng để kiểm tra thuật toán. Bảng dưới là baseline lịch sử trước PR #15; số liệu pipeline sau tích hợp nằm ở bảng cuối mục này. Đây là benchmark riêng của solver (không phải số liệu pipeline chung). Bảng dùng
`geometry.generate_candidates` và `geometry.visibility_matrix` trên bốn mesh thật.
Chạy `python -m setcover.real_study` với `configs/setcover_real.json` từ thư mục gốc.
Mỗi mesh dùng seed 0–29, 120 ứng viên kiểu normal, FOV 90° × 60°, khoảng cách 1–18 m,
góc tới tối đa 60°. Không dò tham số trên các seed này. Mỗi phương pháp giải một lần
trên cùng Vis cho mỗi τ. ILP và LP có giới hạn 10 giây mỗi lần để lấy mốc đối chiếu.
Không so sánh tốc độ. Môi trường chạy là macOS arm64, Python 3.12.15, NumPy 2.5.5, SciPy 1.18.1.

Các ô ghi trung vị [Q1, Q3]. Tỷ lệ phủ toàn mesh nằm trong [0, 1]. Cột cuối đếm số seed
có thể đạt τ toàn mesh bằng mọi ứng viên và số seed lazy thực sự đạt ngưỡng này, trong 30 seed.
Gap = 100 × (k_lazy / k_ILP − 1), tính từng cặp trước khi tổng hợp.

| Mesh | τ trên phần thấy được | Phủ toàn mesh (lazy) | k lazy | k ILP | Cận LP | Gap (%) | Có thể / Đạt |
|---|---:|---|---|---|---|---|---|
| BigBen | 0.95 | 0.555 [0.533, 0.571] | 64.500 [62.000, 67.000] | 64.000 [61.250, 66.000] | 63.852 [60.991, 65.959] | 0.000 [0.000, 1.509] | 0 / 0 |
| BigBen | 1.0 | 0.583 [0.561, 0.599] | 80.000 [77.000, 83.000] | 80.000 [77.000, 83.000] | 80.000 [77.000, 83.000] | 0.000 [0.000, 0.882] | 0 / 0 |
| solarPlant | 0.95 | 0.899 [0.892, 0.907] | 33.000 [31.250, 35.000] | 32.000 [30.250, 33.000] | 31.159 [29.796, 32.587] | 3.125 [0.000, 5.274] | 12 / 0 |
| solarPlant | 1.0 | 0.946 [0.939, 0.953] | 44.000 [42.000, 46.000] | 42.000 [40.500, 45.000] | 42.000 [40.250, 44.500] | 2.532 [2.139, 4.940] | 0 / 0 |
| hoa_hakanaia | 0.95 | 0.948 [0.944, 0.952] | 16.000 [15.250, 16.750] | 15.000 [14.000, 16.000] | 14.558 [13.696, 15.014] | 6.905 [6.250, 13.125] | 30 / 12 |
| hoa_hakanaia | 1.0 | 0.993 [0.986, 0.999] | 23.000 [22.000, 24.000] | 20.500 [20.000, 22.000] | 20.250 [19.500, 21.125] | 12.077 [6.023, 15.000] | 8 / 8 |
| mbs_3k | 0.95 | 0.360 [0.350, 0.375] | 68.000 [67.000, 70.000] | 68.000 [67.000, 69.000] | 67.062 [66.430, 68.735] | 0.000 [0.000, 1.434] | 0 / 0 |
| mbs_3k | 1.0 | 0.378 [0.368, 0.394] | 93.500 [91.250, 96.000] | 93.000 [91.250, 96.000] | 93.000 [91.250, 96.000] | 0.000 [0.000, 0.000] | 0 / 0 |

Cả 240 trường hợp có chứng nhận tối ưu ILP và LP. Với τ = 0,95 trên BigBen,
19/30 lần lazy dùng đúng số camera tối ưu dù không có seed nào cho phép phủ 95%
toàn mesh. Trên solarPlant, 12 tập ứng viên cho phép đạt 95% toàn mesh nhưng lazy
dừng sớm theo mục tiêu cục bộ. Kết quả phụ thuộc mô hình quan sát và tập ứng viên.
Chưa kiểm tra ở đây tính khả thi của đường bay hay độ đúng vật lý của mesh hở.

Tệp real_summary.csv phiên bản mới ghi số cặp hòa, số gap khác 0,
số nghiệm ILP và LP được chứng nhận riêng, cùng trung vị và IQR của gap trên các
cặp ILP được chứng nhận. Không kiểm định Wilcoxon cho greedy so với OPT vì
k_lazy − OPT không âm theo định nghĩa, không phải hai phương pháp cạnh tranh ngang hàng.
Các kiểm định giữa các heuristic khác vẫn giữ nguyên. Nếu thiếu chứng nhận ILP,
summary vẫn được lưu nhưng lệnh báo lỗi; không dùng nhóm thiếu để kết luận toàn bộ.
Tệp real_manifest.json lưu cấu hình và SHA-256 của các tệp nguồn geometry.
Kết quả pipeline chung (sau PR #15) chạy bằng
`python -m setcover.real_study --pipeline-config configs/pipeline.yaml`,
dùng đúng prepare_instance, seed 0–29, τ = 0,95 và budget_seconds của pipeline làm giới hạn thời gian ILP.
Tập ứng viên theo cấu hình pipeline nên khác bảng baseline ở trên; không so trực tiếp hai bảng.
Chạy ngày 22/12/2026 trên nhánh #18 đã merge main (gồm #15), môi trường như trên.

| Mesh | Chứng nhận ILP / LP | Tỷ lệ thấy được | Phủ toàn mesh (lazy) | k lazy | k ILP | Cận LP | Gap (%) | Có thể / Đạt |
|---|---|---|---|---|---|---|---|---|
| hoa_hakanaia | 30/30, 30/30 | 0.9916 [0.9866, 0.9957] | 0.9488 [0.9442, 0.9550] | 14.000 [14.000, 15.000] | 13.000 [13.000, 13.000] | 12.409 [12.105, 12.681] | 8.333 [7.692, 15.385] | 30 / 13 |
| BigBen | 30/30, 30/30 | 0.9956 [0.9935, 0.9976] | 0.9473 [0.9457, 0.9490] | 80.000 [77.250, 81.000] | 73.000 [72.000, 74.000] | 71.358 [70.606, 72.763] | 8.511 [7.131, 9.722] | 30 / 3 |
| solarPlant | 30/30, 30/30 | 0.9892 [0.9856, 0.9964] | 0.9461 [0.9389, 0.9533] | 39.000 [37.000, 40.750] | 35.500 [35.000, 36.750] | 34.203 [33.712, 35.401] | 8.824 [5.927, 11.429] | 30 / 9 |
| mbs_3k | 30/30, 30/30 | 0.9424 [0.9394, 0.9465] | 0.8953 [0.8928, 0.8995] | 150.000 [148.250, 154.000] | 139.000 [137.000, 141.750] | 137.190 [134.584, 139.506] | 8.992 [7.273, 10.277] | 2 / 0 |

Cả 120 trường hợp có chứng nhận tối ưu ILP và LP trong giới hạn thời gian của pipeline, nên mọi gap đều so với tối ưu đã chứng minh.
Trung vị gap của lazy so với tối ưu là 8 đến 9%. Gap này không so được với H(n), vì cận đó chỉ đúng cho τ = 100% và chọn theo số tam giác. τ áp dụng trên phần thấy được:
trên mbs_3k chỉ 94,2% diện tích thấy được từ tập ứng viên, nên mục tiêu 95% toàn mesh chỉ khả thi ở 2/30 seed
và không seed nào đạt. Đây là giới hạn của hình học và tập ứng viên, không phải lỗi solver.

Tác dụng của prune trên cùng các instance: `python -m setcover.prune_study`, trung vị 30 seed, chạy tuần tự.
Mọi lần giải ILP trong bảng đều có chứng nhận tối ưu. p là Wilcoxon chính xác, hiệu chỉnh Holm trên 8 dòng.

| Mesh | τ | k greedy | k greedy + prune | k ILP | Gap greedy (%) | Gap sau prune (%) | Số seed prune giúp | p |
|---|---|---|---|---|---|---|---|---|
| hoa_hakanaia | 0.95 | 14 | 14 | 13 | 8.3 | 7.7 | 4/30 | 0.125 |
| hoa_hakanaia | 1.0 | 21 | 20 | 18 | 16.7 | 11.1 | 16/30 | 1.2e-4 |
| solarPlant | 0.95 | 39 | 38 | 35.5 | 8.8 | 8.2 | 10/30 | 0.006 |
| solarPlant | 1.0 | 48.5 | 48 | 44 | 11.8 | 9.4 | 17/30 | 7.6e-5 |
| BigBen | 0.95 | 80 | 79 | 73 | 8.5 | 8.2 | 7/30 | 0.031 |
| BigBen | 1.0 | 105 | 104 | 94 | 12.5 | 10.7 | 23/30 | <1e-5 |
| mbs_3k | 0.95 | 150 | 150 | 139 | 9.0 | 7.8 | 20/30 | <1e-4 |
| mbs_3k | 1.0 | 272 | 261.5 | 246 | 11.1 | 6.3 | 30/30 | <1e-7 |

Biên thời gian của ILP trên mbs_3k mỏng: khi bốn tiến trình cùng chia CPU, 7/30 seed ở τ = 0,95 hết hạn 10 s.

Không suy rộng sang các cảnh khác. Greedy không giới hạn thời gian; ILP và LP
mỗi phương pháp có giới hạn riêng. Không kết luận về tốc độ từ các số này.

### Mười câu trả lời ngắn

1. **Vì sao NP-hard?** Với đồ thị bất kỳ, tạo một hàng cho mỗi cạnh và một cột cho mỗi
   đỉnh, đánh dấu hai đầu mút. Phủ hết các hàng bằng k cột tương đương Vertex Cover
   kích thước tối đa k khi cho phép chọn tối đa k cột. Phép giảm đa thức áp dụng cho
   Vis tổng quát, chưa chứng minh mọi ma trận đó đều dựng được bằng camera thật.
2. **Greedy chọn gì?** Chọn diện tích mới lớn nhất, hòa thì lấy chỉ số nhỏ nhất.
   Ví dụ sáu mặt bằng nhau, A thấy 1234, B thấy 125, C thấy 346. Greedy chọn A
   rồi cần cả B và C, còn B và C đã đủ. Test kiểm tra gap 50% ở ví dụ này.
3. **Vì sao lazy đúng?** Khi diện tích còn thiếu giảm, gain cũ là cận trên.
   Tính lại phần tử đầu heap rồi so với cận tiếp theo, kể cả thứ tự phá hòa.
   Mỗi lần lấy ra tốn O(log m) cộng số phần tử trong hàng phải đọc lại.
4. **H(n) từ đâu?** Khi còn r mặt, một trong OPT tập phủ ít nhất r/OPT mặt.
   Chia đều chi phí 1 cho các mặt mới, mỗi mặt chịu tối đa OPT/r. Cộng theo
   thứ tự phủ được OPT × H(n) ≤ OPT × (1 + ln n).
5. **Áp dụng cho τ = 95% không?** Lập luận trên đòi phủ đủ và chọn theo số mặt.
   Gọi greedy_lazy với weights="count" và τ = 1 để kiểm tra định lý. Bảng trên
   chọn theo diện tích, kể cả khi τ = 1, nên chỉ báo gap đo được.
6. **Viết ILP thế nào?** Min Σxᵥ với xᵥ, y_f nhị phân, y_f ≤ Σᵥ Vis[f,v]xᵥ
   và Σa_f y_f ≥ τA. A là diện tích hợp các mặt nhìn thấy. Tính coverage từ hợp
   thực của các cột đã chọn vì y_f có thể bỏ qua mặt đã thấy.
7. **Nếu yêu cầu phủ toàn mesh?** Gọi c là tỷ lệ diện tích có thể thấy và g là
   mục tiêu toàn cục. Nếu c < g thì phải bổ sung ứng viên hoặc báo bất khả thi.
   Nếu c ≥ g > 0, truyền τ = g/c vào solver và kiểm tra lại diện tích toàn cục.
8. **LP cho cận gì?** Nới biến sang [0,1] làm rộng miền nghiệm của bài toán min.
   Do đó LP ≤ OPT ≤ k của mọi nghiệm khả thi. Làm tròn phải kiểm tra lại độ phủ.
9. **Hết giờ thì sao?** Nghiệm khả thi là cận trên. Dùng cận đối ngẫu được trả
   về làm cận dưới, giữ nguyên 0 nếu có, ghi thiếu nếu không có. Không tính gap
   theo OPT chưa được chứng nhận. API trả danh sách báo lỗi, solve_ilp giữ trạng thái.
10. **Cùng k có đồng nghĩa cùng chất lượng?** Chỉ xác nhận cùng giá trị mục tiêu
    pha 1 trên Vis đó. Hai tập cùng k có thể khác diện tích nhìn thấy, khoảng cách
    và độ dài tour. Muốn so pha 2 phải lưu chỉ số camera và dùng cùng quy tắc routing.
