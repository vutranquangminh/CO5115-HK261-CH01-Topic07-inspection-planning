# Kịch bản quay video

Video 20–25 phút, mỗi thành viên nói ít nhất 4 phút về phần của mình, có tên trên màn hình và có demo hoặc kết quả (`REQUIREMENTS.md` mục 7). Kịch bản này nhắm tới 22 phút 30 giây.

| Thứ tự | Người nói | Phần | Từ | Đến | Thời lượng | Trạng thái |
|---|---|---|---:|---:|---:|---|
| 1 | Nguyễn Hoàng Việt (TV1) | Bài toán, hình học, visibility | 0:00 | 4:45 | 4:45 | Quay được ngay |
| 2 | Phạm Thành Đạt (TV2) | Set cover | 4:45 | 9:05 | 4:20 | Quay được ngay |
| 3 | Vũ Trần Quang Minh (TV4) | Khoảng cách bay, thực nghiệm | 9:05 | 13:25 | 4:20 | Quay được ngay |
| 4 | Thiều Huy Hoàng (TV3) | TSP, Bircher | 13:25 | 17:45 | 4:20 | Quay được ngay |
| 5 | Tiến Trần (TV5) | Vì sao tách pha mất tối ưu, ACO, kết luận | 17:45 | 22:30 | 4:45 | Chờ số ở 3:05–4:15 |

TV4 nói trước TV3 vì TSP cần ma trận khoảng cách D.

## Chuẩn bị chung

1. Cập nhật mã và kiểm tra máy chạy được:

   ```bash
   git switch main && git pull
   .venv/bin/pip install -r requirements.txt
   .venv/bin/python -m pytest -q
   ```

2. Sinh animation dùng chung cho TV1 và TV4. Kết quả nằm ở `results/pipeline_demo/viz/solarPlant.gif` và `.png`:

   ```bash
   make demo-viz DEMO_MESH=solarPlant
   ```

3. Chạy demo của phần mình. Mỗi bước chờ nhấn Enter, nên người nói tự quyết định nhịp:

   ```bash
   make demo PART=tv1        # tv1, tv2, tv3, tv4, tv5 hoặc all
   python -m viz.demo tv1    # nếu máy không có make (bật .venv trước)
   ```

   Demo chạy mã thật trên solarPlant, seed 0, với cấu hình chung của nhóm. Hình được lưu trong `results/demo/` và tự mở. Bước đầu có thể mất vài giây; riêng TV5 cần khoảng một phút để tính khoảng cách giữa mọi ứng viên, nên cắt đoạn chờ khi dựng. Số trong demo là của **một seed**, chỉ để minh họa; kết quả nói trên video lấy từ bảng 30 seed.
4. Quay màn hình 1920 × 1080, cỡ chữ terminal từ 18 trở lên, tắt thông báo. Thu thử 10 giây để nghe lại tiếng.
5. **Tên trên màn hình:** 5 giây đầu của mỗi phần là thẻ tên gồm họ tên, vai trò và tên phần. Sau đó giữ tên ở góc dưới trong suốt phần nói.
6. Chạy sẵn các lệnh trước khi quay. Lệnh dài thì quay kết quả đã có, không ngồi chờ trên video.
7. Đặt tên file `<thứ tự>-<TVx>.mp4`, ví dụ `1-TV1.mp4`, rồi gửi cho TV5 ghép.

**Lời thoại là gợi ý, hãy nói lại bằng lời của mình.** Người chấm đánh giá việc hiểu thuật toán, chứng minh và độ phức tạp, nên đừng đọc nguyên văn. Lời thoại dài khoảng 3,5 đến 4 phút ở tốc độ nói chậm rãi; thời gian còn lại dành cho thẻ tên, chỉ vào hình và demo. Sau khi thu, kiểm tra phần của mình đủ 4 phút. Nếu một câu không tự giải thích được, xem lại phần báo cáo tương ứng trước khi quay.

Chỉ dùng các con số có trong kịch bản hoặc trong báo cáo. Riêng bảng kết quả bốn pipeline trong `report/04-routing-notes.md` đến từ cấu hình cũ, **không đưa bảng đó lên video**.

---

## 1. TV1: Bài toán, hình học và visibility (4:45)

Nguồn: `report/01-geometry-notes.md`.

| Thời điểm | Hình | Nội dung |
|---|---|---|
| 0:00–0:40 | Thẻ tên, rồi `solarPlant.gif` | Bài toán và cả nhóm |
| 0:40–1:10 | Sơ đồ pipeline | Hai pha |
| 1:10–2:25 | Hình vẽ camera và một tam giác | Bốn kiểm tra visibility |
| 2:25–3:25 | Hình cây hộp bao, bảng 1 của `report/01` | BVH và độ phức tạp |
| 3:25–4:30 | Bảng 2 và bảng 3 của `report/01` | Số ứng viên và cách lấy mẫu |
| 4:30–4:45 | Ma trận Vis | Chuyển sang TV2 |

**0:00 – Bài toán.**

> Xin chào thầy cô. Nhóm chúng em làm đề tài 7: lập kế hoạch bay kiểm tra công trình ba chiều. Em là Nguyễn Hoàng Việt, phụ trách phần hình học. Đầu vào là một mesh tam giác của công trình và một UAV mang camera. Đầu ra là một đường bay khép kín, không va chạm, chụp được phần lớn bề mặt và càng ngắn càng tốt.

**0:40 – Hai pha.**

> Pipeline có hai pha. Trước tiên, chúng em sinh nhiều viewpoint ứng viên và tính mỗi viewpoint nhìn thấy những tam giác nào. Pha một chọn ít viewpoint nhất mà vẫn đủ độ phủ, đó là set cover. Pha hai tìm thứ tự bay ngắn nhất qua các viewpoint đó, đó là bài toán người bán hàng. Cả hai pha đều NP-khó.
>
> Nhóm thử trên bốn mesh từ hai bài báo gốc: tháp BigBen, nhà máy điện mặt trời solarPlant, tượng hoa_hakanaia và tòa nhà mbs. Mesh nhỏ nhất có 225 tam giác, lớn nhất có 2.499.

**1:10 – Bốn kiểm tra.**

> Một viewpoint gồm ba tọa độ và hai góc quay. Camera thấy một tam giác khi đạt đủ bốn điều kiện. Thứ nhất, khoảng cách từ 1 đến 12 mét. Thứ hai, trọng tâm tam giác nằm trong khung nhìn 90 nhân 60 độ. Thứ ba, góc giữa tia nhìn và pháp tuyến không quá 60 độ, để ảnh không bị quá xiên. Thứ tư, không có tam giác nào khác chắn giữa.
>
> Ba điều kiện đầu chỉ là vài phép nhân cộng, còn điều kiện thứ tư phải bắn tia. Vì vậy chúng em xếp phép bắn tia ở cuối. Trên mesh mbs với 800 ứng viên, có gần hai triệu cặp, và ba điều kiện đầu đã loại 99,54 phần trăm. Chỉ còn 9.120 tia phải bắn.
>
> Ứng viên cũng phải hợp lệ: không nằm trong công trình, không nằm dưới đất và không quá gần vật cản. Cả bốn mesh đều có lỗ hở, nên cách đếm số lần tia cắt bề mặt không đáng tin. Chúng em dùng winding number, tức tổng góc khối mà các tam giác bao quanh điểm đó. Giá trị gần 1 là ở trong, gần 0 là ở ngoài, kể cả khi mesh có lỗ nhỏ.

**2:25 – BVH.**

> Nếu mỗi tia thử với mọi tam giác thì chi phí là O(R nhân n), với R là số tia và n là số tam giác. Chúng em dựng cây hộp bao, gọi là BVH. Tia không chạm hộp thì bỏ qua cả nhánh. Khi cây cân bằng, kỳ vọng mỗi tia tốn O(log n). Xấu nhất vẫn là O(n), khi các hộp chồng lên nhau.
>
> Cách chia cây dùng heuristic diện tích bề mặt: hộp càng nhỏ thì tia càng ít khi chạm vào, nên ta chọn nhát cắt có tổng chi phí kỳ vọng nhỏ nhất. Dựng cây tốn O(n log n) khi cây cân bằng, và bộ nhớ là O(n).
>
> Thực nghiệm khớp với phân tích. Khi tăng số mặt từ 144 lên 3.078, cách vét cạn có độ dốc log-log 1,91, gần bậc hai. Ở cỡ lớn nhất, BVH thử ít tam giác hơn 492 lần và nhanh hơn 24,5 lần. Ma trận kết quả rất thưa nên được lưu dạng CSR.

**3:25 – Số ứng viên.**

> Cần bao nhiêu ứng viên? Trên BigBen, với 211 ứng viên thì chỉ khoảng 84 phần trăm bề mặt có thể nhìn thấy. Với 844 ứng viên, con số này là 99,6 phần trăm. Vậy độ phủ thấp trước đây là do thiếu ứng viên, không phải do set cover. Nhóm chọn 0,2 ứng viên trên mỗi mét vuông. Đây là mật độ lớn nhất mà ILP còn chứng minh được tối ưu trong 10 giây ở mọi seed chỉnh tham số.
>
> Chúng em cũng so ba cách lấy mẫu trên 30 seed. Không cách nào thắng ở mọi mesh. Trên BigBen, lấy mẫu đều cần ít viewpoint nhất. Trên solarPlant thì ngược lại, lấy mẫu theo pháp tuyến phủ được 98,9 phần trăm, còn lấy mẫu đều chỉ 92,8 phần trăm.

**4:30 – Chuyển.**

> Kết quả của phần này là ma trận Vis: hàng là tam giác, cột là viewpoint. Bạn Đạt sẽ trình bày cách chọn ít viewpoint nhất từ ma trận này.

**Demo:** `make demo PART=tv1`. Bước 2 và 3 đi cùng bốn kiểm tra và BVH (1:10–3:25), bước 4 mở hình vùng nhìn của một viewpoint. Tỷ lệ loại trong demo khác số 99,54 % vì demo dùng solarPlant, không phải mbs.

**Cần tự giải thích được:** vì sao mesh hở thì phải dùng winding number để biết một điểm nằm trong hay ngoài; vì sao cận O(log n) chỉ là kỳ vọng.

---

## 2. TV2: Set cover (4:20)

Nguồn: `report/03-setcover-notes.md`.

| Thời điểm | Hình | Nội dung |
|---|---|---|
| 0:00–0:40 | Thẻ tên, đồ thị 4 đỉnh | Bài toán và NP-khó |
| 0:40–1:50 | Ví dụ 6 tam giác, hình heap | Greedy và lazy greedy |
| 1:50–2:50 | Chứng minh viết từng dòng | Cận H(n) |
| 2:50–3:25 | Mô hình ILP | ILP và LP |
| 3:25–4:20 | Bảng pipeline ở cuối `report/03` | Kết quả, chuyển sang TV4 |

**0:00 – Bài toán.**

> Em là Phạm Thành Đạt, phụ trách pha một. Ta cần chọn ít viewpoint nhất sao cho diện tích nhìn thấy đạt ít nhất 95 phần trăm phần có thể nhìn thấy. Bài toán này NP-khó, chứng minh bằng quy dẫn từ Vertex Cover. Mỗi cạnh của đồ thị thành một tam giác, mỗi đỉnh thành một viewpoint nhìn thấy các cạnh kề nó. Khi đó phủ hết tam giác bằng k viewpoint tương đương với một vertex cover cỡ k.
>
> Ngưỡng 95 phần trăm được tính trên phần diện tích có ít nhất một ứng viên nhìn thấy. Phần không ứng viên nào thấy là giới hạn của bước sinh ứng viên, nên được báo cáo riêng.

**0:40 – Greedy và lazy greedy.**

> Greedy mỗi vòng chọn viewpoint thêm được nhiều diện tích mới nhất. Greedy không tối ưu. Ví dụ có sáu tam giác bằng nhau: A thấy 1, 2, 3, 4; B thấy 1, 2, 5; C thấy 3, 4, 6. Greedy chọn A trước, rồi vẫn cần cả B và C, tổng cộng ba. Lời giải tối ưu chỉ cần B và C.
>
> Cài trực tiếp thì mỗi vòng phải tính lại lợi ích của mọi viewpoint. Lazy greedy dùng tính submodular: khi tập đã chọn lớn lên, lợi ích của một viewpoint chỉ có thể giảm. Vì vậy giá trị cũ trong heap là cận trên. Ta lấy phần tử đầu heap và tính lại. Nếu nó vẫn không kém phần tử kế tiếp thì chọn luôn, nếu không thì đưa lại vào heap. Kết quả giống hệt greedy thường. Ở cỡ 16.000 tam giác, lazy nhanh hơn khoảng 14 lần.
>
> Về độ phức tạp, greedy trực tiếp tốn O(k nhân nnz), với k là số viewpoint được chọn và nnz là số ô bằng 1 trong ma trận. Lazy greedy có cận xấu nhất không tốt hơn, vì về lý thuyết mọi viewpoint có thể bị đưa lại vào heap ở mỗi vòng. Nhưng khi đo, mỗi viewpoint chỉ bị lấy ra khoảng ba lần trong cả thuật toán. Đồ thị log-log cho độ dốc gần 1, so với gần 2 của cách trực tiếp.

**1:50 – Chứng minh.**

> Greedy cách tối ưu bao xa? Xét trường hợp phủ 100 phần trăm và đếm theo số tam giác. Mỗi lần chọn tốn chi phí 1, chia đều cho các tam giác mới được phủ. Khi còn r tam giác chưa phủ, lời giải tối ưu phủ được chúng bằng OPT viewpoint, nên có một viewpoint phủ ít nhất r chia OPT tam giác. Greedy chọn viewpoint tốt nhất, nên mỗi tam giác mới chịu chi phí không quá OPT chia r.
>
> Cộng theo r từ n xuống 1, ta được OPT nhân H(n), với H(n) không quá ln n cộng 1. Chứng minh này dành cho phủ đủ 100 phần trăm. Với 95 phần trăm và tính theo diện tích, nhóm trích dẫn kết quả của Slavík và Wolsey.

**2:50 – ILP.**

> Để biết khoảng cách thật tới tối ưu, chúng em giải ILP. Biến x_v cho biết có chọn viewpoint v không, biến y_f cho biết tam giác f có được tính là đã phủ không. Tam giác chỉ được tính khi có ít nhất một viewpoint được chọn nhìn thấy nó. Bỏ ràng buộc nguyên, ta có LP, cho cận dưới của lời giải tối ưu.
>
> ILP không phải lúc nào cũng dùng được. Trên một họ bài toán nhân tạo, từ 2.000 tam giác trở lên, solver không chứng minh được tối ưu trong 30 giây, còn greedy chỉ mất vài mili giây. Khi đó cận dưới từ LP vẫn cho biết greedy kém tối đa bao nhiêu.

**3:25 – Kết quả.**

> Chúng em chạy trên bốn mesh thật, mỗi mesh 30 seed, với cấu hình chung của nhóm. ILP chứng minh tối ưu ở cả 120 trường hợp. Greedy dùng nhiều hơn tối ưu khoảng 8 đến 9 phần trăm theo trung vị. Ví dụ trên BigBen, greedy cần 80 viewpoint, còn tối ưu là 73. Khoảng cách này nhỏ hơn nhiều so với cận lý thuyết.
>
> Một kết quả đáng chú ý khác, đo trên mesh khối chữ L: khi tăng ngưỡng từ 95 lên 100 phần trăm, số viewpoint tối ưu tăng từ 19 lên 27,5 theo trung vị. Năm phần trăm bề mặt cuối cùng rất đắt, và đó là lý do nhóm chọn ngưỡng 95 phần trăm.
>
> Đã có tập viewpoint, ta cần biết khoảng cách bay giữa chúng. Mời bạn Minh.

**Demo:** `make demo PART=tv2`. Bước 1 đi cùng ví dụ sáu tam giác (0:40), bước 2 đi cùng kết quả (3:25).

**Cần tự giải thích được:** độ phức tạp O(k · nnz) của greedy trực tiếp; vì sao cận xấu nhất của lazy greedy không tốt hơn; vì sao τ tính trên phần diện tích nhìn thấy được.

---

## 3. TV4: Khoảng cách bay và thực nghiệm (4:20)

Nguồn: `report/04-routing-notes.md` cho thuật toán. Số kết quả lấy từ mục 3 của `report/02-tsp-bircher-notes.md`, chạy đủ 30 seed trên cấu hình hiện tại; TV3 đã đối chiếu 2 seed với runner của TV4 và các cặp có kết quả đều khớp.

| Thời điểm | Hình | Nội dung |
|---|---|---|
| 0:00–0:55 | Thẻ tên, hình lưới voxel | Vật cản và vùng an toàn |
| 0:55–2:00 | Đường A* trên lưới 2D, `solarPlant.gif` | A* và tính đúng đắn |
| 2:00–2:40 | Ba điểm và một đường tắt | Bao đóng metric |
| 2:40–3:10 | `routing_nodes.png` | Đồ thị log-log |
| 3:10–4:20 | Bảng số bên dưới | Thống kê, kết quả, chuyển sang TV3 |

**0:00 – Voxel.**

> Em là Vũ Trần Quang Minh, phụ trách khoảng cách bay và hệ thống thực nghiệm. UAV không thể bay xuyên tường, nên khoảng cách đường thẳng là không đủ. Chúng em chia không gian thành các ô lập phương, gọi là voxel, và đánh dấu các ô chứa công trình. Sau đó vùng cấm được nới rộng thêm bán kính UAV và sai số của lưới. Với ô 2 mét và bán kính 0,4 mét, khoảng nới là 2,13 mét. Đây là khoảng cách trên mô hình lưới. Bay thật vẫn cần kiểm tra va chạm liên tục.
>
> Có một chi tiết quan trọng: phần bên trong công trình cũng phải bị chặn. Nếu chỉ đánh dấu bề mặt, đường bay có thể chui qua lỗ hở của mesh và đi xuyên tòa nhà. Chúng em bắn tia theo sáu hướng từ mỗi ô và đếm số lần cắt bề mặt. Nếu ít nhất bốn hướng cho số lẻ thì ô đó nằm bên trong. Trên BigBen, cách này chỉ đánh dấu nhầm 0,55 phần trăm số ô nằm ngoài.

**0:55 – A*.**

> Trên lưới, mỗi ô nối với 26 ô xung quanh. A* mở rộng ô có tổng nhỏ nhất của quãng đường đã đi và ước lượng quãng còn lại. Ước lượng của chúng em là đường ngắn nhất trên lưới khi không có vật cản. Vật cản chỉ làm đường dài thêm, nên ước lượng không bao giờ vượt quá thực tế. Nó cũng thỏa bất đẳng thức tam giác, nên nhất quán. Vì vậy khi A* lấy đích ra khỏi hàng đợi, đường tìm được là ngắn nhất trên lưới.
>
> Với N ô trống, mỗi lần tìm tốn xấu nhất O(N log N). Đường trên lưới bị gấp khúc nên được làm trơn bằng string pulling.
>
> Làm trơn nghĩa là bỏ các điểm trung gian khi hai điểm nhìn thấy nhau trực tiếp. Chúng em kiểm tra trên một khối lập phương có lời giải chính xác. Với ô nửa mét, đường trên lưới dài hơn tối ưu 25 phần trăm, sau khi làm trơn chỉ còn hơn 4 phần trăm. Với k viewpoint, có thể chạy Dijkstra từ từng điểm, tốn O(k N log N), hoặc chạy A* cho từng cặp.

**2:00 – Bao đóng metric.**

> Làm trơn từng đường riêng lẻ có thể khiến đường thẳng từ A tới C dài hơn đường A qua B rồi tới C. Khi đó bất đẳng thức tam giác bị vỡ, và cận của Christofides mà bạn Hoàng sắp trình bày không còn đúng. Chúng em sửa bằng Floyd–Warshall: nếu đi vòng ngắn hơn thì thay bằng đường vòng, tốn O(k mũ ba) với k viewpoint.
>
> Đường vòng qua B vẫn là một đường bay hợp lệ, nên cách sửa này không tạo ra khoảng cách giả. Nếu ma trận đã là metric thì nó giữ nguyên mọi giá trị.

**2:40 – Scaling.**

> Trên một cảnh khối lập phương, khi lưới tăng từ 936 lên hơn 479 nghìn ô trống, số ô Dijkstra mở rộng có độ dốc log-log 0,94, còn A* là 0,64. A* mở rộng ít ô hơn vì có ước lượng dẫn đường. Đây là phép đo trên một cảnh, không phải kết luận cho mọi công trình.

**3:10 – Thống kê và kết quả.**

> Mỗi cấu hình chạy 30 seed. Các phương pháp dùng chung ứng viên trên từng seed, nên chúng em dùng kiểm định Wilcoxon theo cặp, và hiệu chỉnh Holm vì có nhiều phép so sánh.
>
> Wilcoxon không giả định phân phối chuẩn. Nó xếp hạng độ lớn của các chênh lệch rồi xem dấu dương và dấu âm có cân bằng không. Còn Holm giữ xác suất kết luận nhầm ở mức 5 phần trăm khi kiểm định nhiều lần.

Đưa bảng này lên màn hình: độ dài tour trung vị khi cùng giải bằng LKH, 30 seed.

| Mesh | Greedy (m) | ILP (m) | p sau Holm |
|---|---:|---:|---:|
| BigBen | 637,8 | 623,0 | 2,3·10⁻⁵ |
| hoa_hakanaia | 117,8 | 112,8 | 2,3·10⁻⁵ |
| mbs_3k | 1069 | 1043 | 3,7·10⁻⁸ |
| solarPlant | 371,0 | 356,3 | 3,4·10⁻⁴ |

> Chọn viewpoint bằng ILP cho tour ngắn hơn greedy trên cả bốn mesh, và khác biệt có ý nghĩa thống kê. Nhưng ở 15 trên 120 trường hợp, ILP dùng ít viewpoint hơn mà tour lại dài hơn. Bạn Tiến sẽ quay lại điểm này. Trước đó, bạn Hoàng sẽ trình bày cách tìm thứ tự bay.

**Demo:** `make demo PART=tv4`. Bước 1 đi cùng phần voxel (0:00), bước 2 và 3 đi cùng A* (0:55). Số ô mở rộng trong demo là của một cặp điểm.

**Hình log-log:** sinh đồ thị log-log trước khi quay bằng `.venv/bin/python -m experiments.scaling --out results/scaling --k 3 --seed 0`. Lệnh này chạy vài phút.

**Cần tự giải thích được:** vì sao ước lượng nhất quán thì A* dừng được ngay khi lấy đích ra; Wilcoxon kiểm định điều gì; Holm khác Bonferroni ở đâu.

---

## 4. TV3: TSP và vòng lặp Bircher (4:20)

Nguồn: `report/02-tsp-bircher-notes.md`.

| Thời điểm | Hình | Nội dung |
|---|---|---|
| 0:00–0:30 | Thẻ tên, đồ thị trọng số 1 và 2 | TSP và NP-khó |
| 0:30–1:25 | Hai cạnh cắt nhau được gỡ | 2-opt |
| 1:25–2:25 | MST, ghép cặp, tour | Chứng minh Christofides |
| 2:25–3:10 | Bảng số bên dưới | Kết quả pha 2 |
| 3:10–4:20 | Bảng Bircher | Tái hiện Bircher, chuyển sang TV5 |

**0:00 – Bài toán.**

> Em là Thiều Huy Hoàng, phụ trách pha hai. Cho ma trận khoảng cách, ta tìm tour khép kín ngắn nhất qua mọi viewpoint. Bài toán NP-khó kể cả khi khoảng cách là metric. Từ bài toán chu trình Hamilton, đặt trọng số 1 cho cạnh có trong đồ thị và 2 cho cạnh không có. Đồ thị có chu trình Hamilton khi và chỉ khi có tour dài đúng bằng số đỉnh.
>
> Với bài toán nhỏ, tối đa 16 điểm, chúng em giải chính xác bằng Held-Karp, tức quy hoạch động trên tập con. Thời gian là O(k bình phương nhân 2 mũ k), nên chỉ dùng được để làm mốc tối ưu.

**0:30 – 2-opt.**

> Chúng em bắt đầu bằng nearest neighbour, rồi cải thiện bằng 2-opt. Mỗi bước bỏ hai cạnh và nối lại theo cách khác, tức là đảo một đoạn của tour. Vì khoảng cách đối xứng, chỉ cần bốn giá trị để biết bước đó có lợi không: hai cạnh mới trừ hai cạnh cũ. Một lượt quét đủ tốn O(k bình phương).
>
> Thuật toán dừng khi không còn bước nào làm tour ngắn hơn. Tour luôn ngắn đi sau mỗi bước, và số tour là hữu hạn, nên thuật toán chắc chắn dừng. Nhưng kết quả chỉ là tối ưu cục bộ.
>
> Để nhanh hơn, mỗi đỉnh chỉ thử 10 láng giềng gần nhất. Giới hạn này là heuristic, có thể bỏ sót bước cải thiện. Trong thực nghiệm với 1.000 điểm, nó nhanh hơn khoảng 23 lần mà tour không dài hơn.

**1:25 – Christofides.**

> 2-opt không có cận hằng số, còn Christofides thì có. Đầu tiên dựng cây khung nhỏ nhất. Bỏ một cạnh của tour tối ưu ta được một cây khung, nên cây nhỏ nhất không dài hơn OPT. Tiếp theo, ghép cặp các đỉnh bậc lẻ với tổng nhỏ nhất. Rút tour tối ưu về các đỉnh lẻ rồi lấy xen kẽ các cạnh, ta được hai cách ghép cặp có tổng không quá OPT. Vậy cách ghép tốt nhất không quá một nửa OPT.
>
> Cộng lại, tour không quá 1,5 lần OPT. Bất đẳng thức tam giác được dùng hai lần, nên bước bao đóng metric của bạn Minh là bắt buộc.
>
> Một cách đơn giản hơn là double-tree: nhân đôi mọi cạnh của cây khung rồi bỏ các đỉnh lặp, cho cận 2 lần OPT. Christofides tốt hơn vì chỉ thêm các cạnh ghép cặp, nhưng bước ghép cặp tốn O(k mũ ba), chậm hơn nhiều.

**2:25 – Kết quả.**

Đưa bảng này lên màn hình: gap trung vị so với LKH trên tập viewpoint của ILP, 30 seed.

| Mesh | NN | 2-opt NL10 | Christofides | Double-tree |
|---|---:|---:|---:|---:|
| BigBen | 20,8 % | 5,2 % | 11,6 % | 36,2 % |
| mbs_3k | 21,1 % | 4,9 % | 13,1 % | 36,7 % |
| solarPlant | 18,3 % | 3,4 % | 10,9 % | 31,0 % |

> LKH là bộ giải có sẵn, nhóm chỉ dùng làm mốc so sánh. Trên ba mesh này, 2-opt cách LKH khoảng 3 đến 5 phần trăm, tốt hơn Christofides dù không có cận lý thuyết. Trên các instance nhỏ của hoa_hakanaia, Held-Karp cho lời giải tối ưu, và LKH đạt tối ưu ở cả 60 trường hợp.
>
> Giải tour không phải phần tốn thời gian: mọi phương pháp đều dưới 0,4 giây. Phần tốn nhất là tính ma trận khoảng cách, khoảng một phút cho mỗi trường hợp của mbs.

**3:10 – Bircher.**

> Nhóm cũng cài lại ý tưởng của Bircher năm 2016. Mỗi tam giác có một viewpoint. Thuật toán lặp lại hai bước: giải TSP, rồi dời từng viewpoint để rút ngắn hai chặng bay kề nó. Bài báo giải một bài toán tối ưu ở bước dời, còn chúng em lấy 30 mẫu và giữ mẫu tốt nhất, nên đây là một biến thể.
>
> Trên BigBen, sau 8 vòng, tour giảm từ 1.738 xuống 988 mét nhưng chưa hội tụ. Pipeline hai pha cho tour 758 mét. Hai con số này không cùng điều kiện: Bircher phủ 100 phần trăm với 526 điểm dừng, còn hai pha phủ 99,2 phần trăm với khoảng 114 điểm dừng. Vì vậy đây là một đánh đổi, không phải kết luận về bài báo gốc.
>
> Bircher đưa khoảng cách vào việc chọn vị trí chụp. Bạn Tiến sẽ cho thấy vì sao điều đó quan trọng.

**Demo:** `make demo PART=tv3`. Bước 1 so các tour (2:25), bước 2 mở hình nearest neighbour cạnh 2-opt (0:30). Đặt `LKH_BIN` để có dòng LKH; thiếu nó thì demo bỏ dòng này và cột gap. Quãng bay ghi trên hình ngắn hơn bảng dưới 1 m vì hình vẽ lại đường bay.

**Cần tự giải thích được:** vì sao số đỉnh bậc lẻ luôn chẵn; độ phức tạp O(k² · 2^k) của Held-Karp; vì sao gap so với LKH không phải gap so với tối ưu.

---

## 5. TV5: Vì sao tách pha mất tối ưu, thuật toán gộp và kết luận (4:45)

Nguồn: `report/05-joint-problem-notes.md`.

| Thời điểm | Hình | Nội dung |
|---|---|---|
| 0:00–1:15 | Thẻ tên, `corner.gif` | Phản ví dụ |
| 1:15–2:00 | Công thức điểm số | Distance-aware greedy |
| 2:00–3:05 | Sơ đồ một con kiến | ACO |
| 3:05–4:15 | `solarPlant_joint.gif`, bảng kết quả | Kết quả |
| 4:15–4:45 | Slide kết luận | Kết luận cả nhóm |

**0:00 – Phản ví dụ.**

> Em là Tiến Trần, phụ trách phần mở rộng. Câu hỏi là: nếu giải tối ưu cả hai pha thì kết quả có tối ưu không? Câu trả lời là không. Đây là một góc nhà với hai bức tường. Hai viewpoint A và C đứng xa, mỗi viewpoint thấy trọn một tường. Ba viewpoint B đứng sát góc, mỗi viewpoint chỉ thấy một dải.
>
> Pha một chọn ít viewpoint nhất, nên bắt buộc chọn A và C. Hai điểm này cách nhau 10 mét, nên UAV bay 20 mét. Lời giải gộp dùng ba ảnh ở góc nhà và chỉ bay 40 xăng-ti-mét, ngắn hơn 50 lần. Khi ba điểm B tiến lại gần nhau, tỷ số này tăng không giới hạn. Vậy pipeline hai pha không có cận hằng số, dù từng pha được giải tối ưu.
>
> Chứng minh rất ngắn. Nếu thiếu A thì phải dùng cả ba điểm B, thiếu C cũng vậy. Còn nếu có cả A và C thì tour dài ít nhất 2L. Tour qua ba điểm B chỉ dài 4 epsilon. Tỷ số là L chia 2 epsilon, nên cho epsilon tiến tới 0 thì tỷ số tiến tới vô cùng. Chúng em đã vét cạn mọi khả năng và ra đúng kết quả này.

**1:15 – Distance-aware greedy.**

> Cách sửa thứ nhất là đưa quãng bay vào greedy. Điểm của một viewpoint bằng diện tích mới chia cho 1 cộng lambda nhân quãng đường phải bay thêm. Lazy greedy không dùng được ở đây, vì chi phí chèn có thể giảm khi tour lớn lên, nên giá trị cũ không còn là cận trên. Phương pháp này rất nhanh nhưng có hạn chế: bước đầu tiên chưa có tour, nên nó vẫn không giải được chính phản ví dụ vừa rồi.
>
> Về độ phức tạp, mỗi lần chọn phải thử chèn mọi ứng viên vào mọi cạnh của tour, nên tổng cộng tốn O(m nhân k bình phương), cộng thêm nnz để cập nhật diện tích.

**2:00 – ACO.**

> Cách thứ hai là đàn kiến, cụ thể là MAX-MIN Ant System. Mỗi con kiến đi từ viewpoint này sang viewpoint khác và dừng khi đủ độ phủ. Các điểm đã đi qua là tập được chọn, và thứ tự đi là tour. Vì vậy hai quyết định được đưa ra cùng lúc. Kiến ưu tiên điểm thêm nhiều diện tích, ở gần, và có nhiều pheromone. Sau đó chúng em bỏ các viewpoint thừa và chạy 2-opt.
>
> Mỗi vòng lặp, các tour tốt được cộng thêm pheromone. Lượng pheromone bị giữ trong một khoảng, để thuật toán không kẹt sớm vào một lời giải. Bộ nhớ là O(m bình phương) với m ứng viên. ACO không có đảm bảo về chất lượng trong thời gian hữu hạn.
>
> Tham số được chọn trên một mesh riêng là hoa_hakanaia, với các seed riêng, không dùng mesh báo cáo. Mỗi lần chạy có 20 con kiến và 50 vòng lặp, tức 1.000 lời giải. Để so sánh công bằng, chúng em cho pipeline hai pha cũng thử 1.000 tour với các điểm khởi đầu ngẫu nhiên.

**3:05 – Kết quả.**

> **[CHỜ SỐ: hai nghiên cứu đang chạy lại, có thêm ILP + LKH và mật độ ứng viên 0,2/m². Chưa quay đoạn này.]**

**4:15 – Kết luận.**

> Tóm lại, nhóm đã xây dựng một pipeline hoàn chỉnh từ mesh tới đường bay, đo khoảng cách tới tối ưu ở từng pha, và chỉ ra khi nào việc tách hai pha gây mất mát. Hạn chế chính là khoảng cách bay được tính trên mô hình lưới, và nhóm mới thử trên bốn mesh. Mã nguồn, cấu hình và seed đều nằm trong repository. Cảm ơn thầy cô đã theo dõi.

**Demo:** `make demo PART=tv5`. Bước 1 đi cùng phản ví dụ (0:00), bước 2 so ILP + 2-opt, distance-aware greedy và ACO (3:05).

**Chuẩn bị hình:** `.venv/bin/python -m viz --out results/tv5/viz` sinh `corner.gif`. File `solarPlant_joint.gif` do `python -m extensions.real_study --animate solarPlant` sinh sau khi chạy nghiên cứu.

**Cần tự giải thích được:** chứng minh tỷ số L / (2ε) không bị chặn; vì sao dùng nhiều viewpoint hơn vẫn có thể bay ngắn hơn; vai trò của α, β và ρ.

---

## Kiểm tra trước khi nộp

- [ ] Tổng thời lượng từ 20 đến 25 phút, mỗi người ít nhất 4 phút.
- [ ] Mỗi phần có tên người nói trên màn hình.
- [ ] Mỗi phần có thuật toán, chứng minh hoặc đảm bảo, độ phức tạp, và demo hoặc kết quả.
- [ ] Số trên video khớp với báo cáo bản cuối.
- [ ] Không còn đoạn nào ghi "CHỜ SỐ".
- [ ] Mở link video bằng cửa sổ ẩn danh để chắc chắn người xem không cần đăng nhập.
